"""Trace archived ground tracks to globally resolved members of the frozen master."""
import os
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd
from pyarrow.parquet import ParquetFile

from .full_coordinate_catalogue import member_key
from .io import digest, read_summary, save_json
from .alias_closure_v25 import literal


def history(base, m):
    challenge = m / "motion/private_candidates.parquet"
    if digest(challenge) != read_summary(challenge.with_name("receipt.json"))["output"]:
        raise ValueError("Changed challenge membership")
    block = pd.read_parquet(challenge).rename(columns={"owner": "origin"})
    if len(block) != 564 or not (block.ids.map(member_key) == block.key).all():
        raise ValueError("Challenge archive identity changed")
    blocks = [block.assign(route="challenge")]
    for p in sorted((base / "v2.6/private_motion/ordinary").glob("*.members.parquet")):
        core = p.name[:-len(".members.parquet")]
        count = read_summary(p.with_name(core + ".json"))["tracks"]
        if ParquetFile(p).metadata.num_rows != count:
            raise ValueError("Changed ordinary-field denominator")
        if count:
            df = pd.read_parquet(p, columns=["ids"])
            blocks.append(df.assign(key=df.ids.map(member_key), origin=core, route="ordinary", parent=digest(p)))
    return pd.concat(blocks, ignore_index=True)


def run(base):
    m = base / "v2.7/main-production"
    c = m / "closure"
    out = base / "v2.8/motion-lineage"
    out.mkdir(exist_ok=True, parents=True)
    tracks = history(base, m)
    tracks["trajectory"] = np.arange(len(tracks), dtype=np.int64)
    tracks["n"] = tracks.ids.map(len)
    wants = tracks[["trajectory","ids"]].explode("ids").rename(columns={"ids":"id"})
    if wants.duplicated().any():
        raise ValueError("Duplicate detection in an archived trajectory")
    masters = read_summary(m / "master_catalogue.json")
    binding = dict(master=masters["database_sha"], partitions=digest(c/"member_partitions.json"),
                   history=digest(m/"motion/private_candidates.parquet"),
                   inputs=sorted(set(tracks.parent)), code=digest(Path(__file__)))
    marker = out / "inputs.json"
    if marker.exists() and read_summary(marker) != binding:
        raise ValueError("Lineage input changed")
    save_json(marker,binding)
    db = duckdb.connect()
    db.execute("SET threads=16")
    db.execute("SET memory_limit='40GB'")
    db.execute("SET temp_directory=?", [os.environ["TMPDIR"]])
    db.register("wanted", wants)
    db.execute("CREATE TABLE requests AS SELECT *,hash(id)%128 AS bucket FROM wanted")
    db.execute(f"ATTACH {literal(c/'master.duckdb')} AS frozen (READ_ONLY)")
    paths = read_summary(c/"member_partitions.json")
    folders = sorted({(c/p).parent for p in paths})
    hits = []
    for folder in folders:
        bucket = int(folder.name.split("=")[1])
        dest = out / ("bucket-%03d.parquet" % bucket)
        if not dest.exists():
            q = "SELECT DISTINCT w.trajectory,w.id,m.key_id FROM read_parquet(?) m JOIN (SELECT * FROM requests WHERE bucket=?) w USING(id)"
            part = dest.with_suffix(".part")
            db.execute("COPY (" + q + ") TO " + literal(part) + " (FORMAT PARQUET)",[str(folder/"*.parquet"),bucket])
            part.replace(dest)
        hits.append(str(dest))
    db.read_parquet(hits).create_view("all_hits")
    db.execute("""CREATE TABLE matches AS SELECT h.trajectory,h.key_id,count(*) AS overlaps,
              p.physical_id,p.origin,p.status,p.size AS source_members,(a.key_id IS NOT NULL) AS adopted
              FROM all_hits h JOIN frozen.picked p USING(key_id)
              LEFT JOIN frozen.accepted_ids a USING(key_id)
              GROUP BY ALL""")
    pairs = db.sql("FROM matches").fetchdf()
    coordinates = []
    for origin, group in pairs.loc[pairs.adopted].groupby("origin"):
        ids = group.physical_id.unique().tolist()
        data = pd.read_parquet(m/"origins"/(origin+".parquet"), filters=[("physical_id","in",ids)],
                               columns=["physical_id","pm_e","pm_n","cov4","mode","r","span_years","source_flags"])
        coordinates.append(data)
    if coordinates:
        f = pd.concat(coordinates,ignore_index=True)
        if f.physical_id.duplicated().any():
            raise ValueError("Adopted physical identity repeats")
        f["speed"] = np.hypot(f.pm_e, f.pm_n)
        sig = []
        for row in f.itertuples():
            if pd.isna(row.speed):
                sig.append(np.nan)
                continue
            cov = np.asarray(row.cov4).reshape(4,4)[np.ix_([1,3],[1,3])]
            u = np.array([row.pm_e,row.pm_n])
            sig.append(np.sqrt(u @ np.linalg.solve(cov,u)))
        f["motion_significance"] = sig
        pairs = pairs.merge(f.drop(columns="cov4"),on="physical_id",how="left",validate="many_to_one")
    pairs.to_parquet(out/"private_matches.parquet", index=False)
    classifications = []
    by = dict(tuple(pairs.groupby("trajectory")))
    for row in tracks.itertuples():
        group = by.get(row.trajectory)
        accepted = group.loc[group.adopted] if group is not None else None
        if accepted is None or accepted.empty:
            state = "unowned" if group is None else "conflict_or_unresolved"
        elif len(accepted)>1:
            state = "split_across_adopted"
        else:
            r = accepted.iloc[0]
            state = ("exact" if row.n==r.overlaps==r.source_members else
                     "merged" if row.n==r.overlaps else "partial")
            if r.status != "finite":
                state += "_null"
        classifications.append(state)
    tracks["outcome"] = classifications
    tracks.to_parquet(out/"private_trajectories.parquet",index=False)
    accepted = pairs.loc[pairs.adopted].drop_duplicates("physical_id")
    rates = []
    for low,high in [(0,50),(50,100),(100,300),(300,1000),(1000,np.inf)]:
        g = accepted.loc[accepted.speed.ge(low) & accepted.speed.lt(high)]
        rates.append(dict(speed_lower=low,n=len(g),conditional_mahalanobis_ge5=int(g.motion_significance.ge(5).sum())))
    save_json(out/"summary.json", dict(master=masters["database_sha"],candidates=len(tracks),
              unique_requested_detections=wants.id.nunique(),distinct_adopted=len(accepted),
              speed_bins=rates,nulls=int(accepted.speed.isna().sum()),outcomes=tracks.groupby(["route","outcome"]).size().rename("n").reset_index().to_dict("records"),
              scope="Actual detection overlap with signed master. Measured speed and conditional two-axis significance refer to distinct adopted sources."))


if __name__ == "__main__":
    if not os.environ.get("SLURM_JOB_ID"):
        raise SystemExit("Use an allocated node")
    run(Path(os.environ["PSCRATCH"]) / "deep-proper-motion")
