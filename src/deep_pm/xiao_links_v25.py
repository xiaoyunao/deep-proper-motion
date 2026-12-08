"""Explain exact SDSS-member overlap with Xiao on a shared native footprint."""
import argparse
import json
import os
from pathlib import Path
from time import monotonic

from astropy.io import fits
import duckdb
import numpy as np
import pandas as pd

from .alias_closure_v25 import literal, signed_tables
from .footprint_counts_v25 import inside, magnitude, support_mask
from .io import digest, save_json
from .paper_readout_v25 import BASELINE, CLOSURE


def xiao_identity_cache(xiao, output, mask, mask_sha):
    fingerprint=[xiao.stat().st_size,xiao.stat().st_mtime_ns]
    out=output/"xiao_shards"
    out.mkdir(parents=True,exist_ok=True)
    files=[]
    with fits.open(xiao,memmap=True,character_as_bytes=True) as hdul:
        table=hdul[1].data
        for offset in range(0,len(table),2000000):
            file=out/f"block-{offset:09d}.parquet"
            proof=file.with_suffix(".json")
            ticket=dict(fingerprint=fingerprint, mask=mask_sha, implementation=digest(Path(__file__)), offset=offset)
            if proof.exists():
                old=json.loads(proof.read_text())
                if old["ticket"]!=ticket or old["sha256"]!=digest(file):
                    raise ValueError("Changed Xiao identity shard")
            else:
                block=table[offset:offset+2000000]
                location=inside(mask,block["RA"],block["DEC"])
                chosen=np.flatnonzero(location)
                v=block[chosen]
                data=pd.DataFrame(dict(index_xiao=offset+chosen,
                    alias=np.char.strip(v["objID"].astype("U32")),
                    pm_source=np.char.strip(v["PM_SOURCE"].astype("U12")),
                    desi_shape=np.char.strip(v["TYPE_DESI"].astype("U12")),
                    r_index=magnitude(v["MAG_R"].astype(float))))
                draft=file.with_suffix(".tmp")
                data.to_parquet(draft,index=False,compression="zstd")
                draft.replace(file)
                save_json(proof,dict(ticket=ticket,sha256=digest(file),rows=len(data)))
            files.append(file)
    return "["+",".join(literal(p) for p in files)+"]"


def run(base, work, xiao):
    start=monotonic()
    root=base/"joint"
    if digest(root/"catalogue/v22_catalogue_ownership_summary.json")!=CLOSURE:
        raise ValueError("Wrong source baseline")
    reg=root/"registration/private_full_coordinate_plan.json"
    entries=json.loads(reg.read_text())["cores"]
    binding=json.loads((root/"catalogue/private_closure_binding.json").read_text())
    plan_sha=digest(reg)
    if binding["plan_sha256"]!=plan_sha:
        raise ValueError("Wrong physical core set")
    chosen=signed_tables(entries,work/"member_links","private_links.parquet","digest")
    mask,point=support_mask(root)
    shape_sha=digest(point)
    private=work/"private_xiao_linkage"
    catalogue=xiao_identity_cache(xiao,private,mask,shape_sha)
    src_catalogue=literal(root/"catalogue/catalogue.duckdb")
    with duckdb.connect(str(private/"comparison.duckdb")) as db:
        db.execute("set threads=?", [min(8,int(os.environ["SLURM_CPUS_PER_TASK"]))])
        db.execute("set memory_limit='28GB'")
        db.execute("set temp_directory=?",[str(private/"spill")])
        db.execute(f"ATTACH {src_catalogue} AS frozen (READ_ONLY)")
        db.execute(f"CREATE OR REPLACE TABLE xiao AS SELECT * FROM read_parquet({catalogue})")
        db.execute(f"""CREATE OR REPLACE TABLE candidate AS
              SELECT a.index_xiao,l.src FROM xiao a JOIN read_parquet({chosen}) l
              ON a.alias=l.alias WHERE l.survey='SDSS'
                AND regexp_full_match(a.alias,'[0-9][0-9]+') AND a.alias!='0'""")
        db.execute("""CREATE OR REPLACE TABLE old_multiple AS
                SELECT index_xiao FROM candidate GROUP BY index_xiao HAVING count(*)>1""")
        db.execute("""CREATE OR REPLACE TABLE new_multiple AS
                SELECT src FROM candidate GROUP BY src HAVING count(*)>1""")
        db.execute("""CREATE OR REPLACE TABLE accepted_links AS
               SELECT c.* FROM candidate c ANTI JOIN old_multiple USING(index_xiao)
               ANTI JOIN new_multiple USING(src)""")
        counts=db.execute("""SELECT pm_source,desi_shape,r_index,count(*) n,
                 count(*) FILTER(WHERE l.src IS NOT NULL) baseline_exact,
                 count(*) FILTER(WHERE a.index_xiao IS NOT NULL AND l.src IS NULL) ambiguous,
                 count(*) FILTER(WHERE a.index_xiao IS NULL) no_exact_member
                 FROM xiao x LEFT JOIN accepted_links l USING(index_xiao)
                 LEFT JOIN (SELECT DISTINCT index_xiao FROM candidate) a USING(index_xiao)
                 GROUP BY ALL ORDER BY pm_source,desi_shape,r_index""").fetchall()
        parent=db.execute("SELECT count(*) FROM xiao").fetchone()[0]
        linked=db.execute("SELECT count(*) FROM accepted_links").fetchone()[0]
        missing_frozen=db.execute("SELECT count(*) FROM accepted_links ANTI JOIN frozen.accepted USING(src)").fetchone()[0]
        if missing_frozen or sum(v[3] for v in counts)!=parent or sum(v[4] for v in counts)!=linked:
            raise ValueError("Different common-footprint or frozen source denominator")
        if any(v[3]!=sum(v[4:]) for v in counts):
            raise ValueError("Xiao linkage outcomes do not close")
        db.execute("checkpoint")
    save_json(work/"public/v25_xiao_member_closure_summary.json",dict(baseline=BASELINE,closure_sha256=CLOSURE,
        registration_sha256=plan_sha,native_geometry_sha256=shape_sha, xiao_common_footprint_rows=parent,
        exact_baseline_pairs=linked,counts=counts,
        columns=["pm_source","desi_shape","desi_r_index","xiao_rows","exact_sdss_member","identity_ambiguous","no_exact_sdss_member"],
        r_groups=["missing_or_invalid","<20","20-21","21-22","22-23",">=23"],
        elapsed_seconds=monotonic()-start,slurm_job=os.environ["SLURM_JOB_ID"],
        scope="Exact shared published SDSS detection identity, reciprocal unique; photometry is DESI r. The no-exact-member category includes different run membership and positional matches pending separate verification."))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("base",type=Path);p.add_argument("output",type=Path);p.add_argument("xiao",type=Path)
    a=p.parse_args()
    if not os.getenv("SLURM_JOB_ID"):p.error("Use Slurm")
    run(a.base,a.output,a.xiao)
