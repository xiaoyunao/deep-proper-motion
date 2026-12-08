"""Recover cross-catalogue alias evidence by exact physical member identities."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic

import duckdb

from .continuous_reference import verify_directory
from .io import digest, save_json
from .paper_readout_v25 import BASELINE, CLOSURE


def label_digest(source, promised):
    receipt = source/"run_manifest.json"
    if digest(receipt) != promised:
        raise ValueError("Changed source manifest")
    stages = json.loads(receipt.read_text())["stages"]
    outputs = {name:value for v in stages.values() if v[-1]["state"] == "completed"
               for name,value in v[-1]["outputs"].items()}
    return outputs["external_labels.csv"]


def recover_labels(entry, output):
    import pandas as pd

    source = Path(entry["source"])
    expected = label_digest(source, entry["source_receipt_sha256"])
    repair = output/"recovered_labels"/entry["core"]/"external_labels.csv"
    repair.parent.mkdir(parents=True, exist_ok=True)
    if repair.is_file():
        if digest(repair) != expected:
            raise ValueError("Changed recovered label file")
        return
    verify_directory(source, ("detections.csv", "nsc_object.csv"))
    frame = pd.read_csv(source/"detections.csv", usecols=["detection_id", "exposure_id"], dtype=str)
    raw = pd.read_csv(source/"nsc_object.csv", usecols=["measid", "exposure", "objectid"], dtype=str)
    early = frame.detection_id.str.startswith("SDSS:")
    late = frame.detection_id.str.startswith("NSC:") & frame.exposure_id.str.startswith("NSC:")
    if not (early | late).all() or frame.detection_id.duplicated().any():
        raise ValueError("Unsupported physical detection in label reconstruction")
    frame["original_object_id"] = frame.detection_id.str[5:]
    # Published NSC serials can be reused by different exposures. The
    # normalized table preserves both the physical serial and exposure.
    nsc_keys = pd.MultiIndex.from_arrays([frame.loc[late, "detection_id"].str[4:].str.split("@", n=1).str[0],
                                         frame.loc[late, "exposure_id"].str[4:]])
    aliases = raw.set_index(["measid", "exposure"], verify_integrity=True).objectid.reindex(nsc_keys)
    if aliases.isna().any():
        raise ValueError("Missing NSC physical label in signed raw measurements")
    frame.loc[late, "original_object_id"] = aliases.to_numpy()
    tmp = repair.with_suffix(".tmp")
    frame[["detection_id", "original_object_id"]].to_csv(tmp, index=False)
    if digest(tmp) != expected:
        raise ValueError("Recovered labels do not reproduce original signed bytes")
    tmp.replace(repair)
    print("Reproduced frozen label bytes", entry["core"], flush=True)


def core(task, memory_limit="768MB"):
    root,output,entry=task
    label=entry["core"]
    source=Path(entry["source"])
    origin=root/"catalogue/index"/label
    claim=origin/"claims.parquet"
    claim_meta=origin/"private_index_receipt.json"
    folder=output/"member_links"/label
    folder.mkdir(parents=True,exist_ok=True)
    target=folder/"private_links.parquet"
    proof=folder/"receipt.json"
    ticket=dict(closure=CLOSURE,source=entry["source_receipt_sha256"],
                claim_metadata=digest(claim_meta),implementation=digest(Path(__file__)))
    if proof.exists():
        r=json.loads(proof.read_text())
        # Previous code only wrote receipts when the key was already text.
        prior = [dict(ticket, implementation=version) for version in (
            "c260651e27f5827e5ceecc9f6b4c1456530753504a962134904f3e39f40c87d3",
            "e2345fb1337fbc9af50e831ccfeee9574db37fa73d225ceaa6c4d5149f409d29",
            "a8b3896c3b670737693cd71087edc167446fe61ad05e700c8d094cfba8c00a6d",
            "9ba33324b424a94dbc168d6fda53729e8ac06b413ac5e3e08166778cb3fac943",
            "5c00a83a1ba677edfbed35fe808c4fad3dd5bb2dd45de2156da0ce1053a0d8aa",
        )]
        if r["ticket"] not in (ticket, *prior) or r["digest"] != digest(target):
            raise ValueError("Changed signed member links")
        return r
    recovered = output/"recovered_labels"/label/"external_labels.csv"
    labels = recovered if recovered.is_file() else source/"external_labels.csv"
    if digest(labels) != label_digest(source, ticket["source"]):
        raise ValueError("Changed detection label source")
    if digest(claim)!=json.loads(claim_meta.read_text())["files"][claim.name]:
        raise ValueError("Changed final membership evidence")
    # Every accepted physical claim is already unique in the frozen closure.
    # Keep every alias for global ambiguity detection instead of voting a winner.
    # A DuckDB in-memory database defaults to a shared .tmp beneath the
    # checkout. Isolate spill files so concurrent core reductions cannot
    # delete another worker's spill on connection close.
    with TemporaryDirectory(prefix="spill-", dir=folder) as spill, duckdb.connect(
            config={"threads": "1", "memory_limit": memory_limit,
                    "preserve_insertion_order": "false", "temp_directory": spill}) as db:
        lex=lambda p:str(p).replace("'","''")
        attrs=lex(labels)
        claims=lex(claim)
        # Only requested, already unique physical claims can enter this
        # reduction. Probe their small hash table while reading labels, then
        # check matched-label uniqueness. A large unclaimed input does not
        # require a full-size temporary grouping.
        db.execute(f"""CREATE TEMP TABLE evidence AS
            SELECT c.src, c.detection_id::VARCHAR detection_id, l.original_object_id alias
            FROM read_csv_auto('{attrs}',all_varchar=true,header=true) l
            JOIN read_parquet('{claims}') c ON c.detection_id::VARCHAR=l.detection_id
            WHERE l.original_object_id IS NOT NULL""")
        if db.execute("SELECT 1 FROM evidence GROUP BY detection_id HAVING count(*)>1 LIMIT 1").fetchone():
            raise ValueError("Duplicate label on a frozen physical claim")
        db.execute("""CREATE TEMP TABLE linked AS
            SELECT src, split_part(detection_id,':',1) survey, alias, count(*) measurements
            FROM evidence GROUP BY ALL""")
        draft=target.with_suffix(".tmp")
        db.execute(f"COPY linked TO '{lex(draft)}' (FORMAT PARQUET,COMPRESSION ZSTD)")
        incidences=db.execute("SELECT count(*), coalesce(sum(measurements),0) FROM linked").fetchone()
        total=db.execute(f"SELECT count(*) FROM read_parquet('{claims}')").fetchone()[0]
    draft.replace(target)
    summary=dict(ticket=ticket,digest=digest(target),evidence_rows=incidences[0],
                 linked_measurements=incidences[1],all_claimed_measurements=total)
    save_json(proof,summary)
    return summary


def regular_core(task):
    try:
        return core(task)
    except duckdb.OutOfMemoryException:
        # A few dense cores need a larger hash table. Defer this task until
        # all regular workers exit so the large limit is safe on a shared node.
        print("Defer dense member core", task[2]["core"], flush=True)
        return None


def run(base, output, workers, start, stop, pilot, rebuild_labels=()):
    root=base/"joint"
    closed=root/"catalogue/v22_catalogue_ownership_summary.json"
    if digest(closed)!=CLOSURE:raise ValueError("Wrong science closure")
    receipt=json.loads(closed.read_text())
    if any(receipt[k]!=0 for k in ("exterior_archived","shared_detection_claims",
                                    "exact_identical_member_state_clones_collapsed","competing_source_quarantine")):
        raise ValueError("This exact member-link route needs all origin claims in the closed sample")
    reg=root/"registration/private_full_coordinate_plan.json"
    signature=digest(reg)
    if json.loads((root/"catalogue/private_closure_binding.json").read_text())["plan_sha256"]!=signature:
        raise ValueError("Registry changed")
    entries=json.loads(reg.read_text())["cores"]
    if pilot:
        import numpy as np
        selection=[entries[j] for j in np.linspace(0,len(entries)-1,96,dtype=int)]
        tag="pilot96"
    else:
        if not 0<=start<stop<=len(entries):raise ValueError("Invalid core interval")
        selection=entries[start:stop]
        tag=f"{start}-{stop}"
    t=monotonic()
    by_id = {e["core"]:e for e in selection}
    for label in rebuild_labels:
        recover_labels(by_id[label], output)
    tasks = [(root, output, e) for e in selection]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        reports = list(pool.map(regular_core, tasks, chunksize=2))
    deferred = [i for i, result in enumerate(reports) if result is None]
    for i in deferred:
        reports[i] = core(tasks[i], memory_limit="8GB")
    totals={k:sum(r[k] for r in reports) for k in ("evidence_rows","linked_measurements","all_claimed_measurements")}
    save_json(output/"public"/f"v25_member_links_{tag}_summary.json",dict(baseline=BASELINE,closure_sha256=CLOSURE,
        registration_sha256=signature,cores=len(reports),dense_serial_cores=len(deferred),reproduced_label_cores=len(rebuild_labels),**totals,elapsed_seconds=monotonic()-t,
        slurm_job=os.environ["SLURM_JOB_ID"],
        scope="Physical member-to-input alias incidences. A split alias or combined track can have multiple links; full catalogue identity requires additional conflict checks and geometric ownership."))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("base",type=Path);p.add_argument("output",type=Path)
    p.add_argument("--workers",type=int,default=6);p.add_argument("--start",type=int,default=0)
    p.add_argument("--stop",type=int,default=0);p.add_argument("--pilot",action="store_true")
    p.add_argument("--rebuild-labels", nargs="+", default=[])
    a=p.parse_args()
    if not os.getenv("SLURM_JOB_ID") or not 1<=a.workers<=int(os.environ["SLURM_CPUS_PER_TASK"]):
        p.error("Use assigned Slurm CPUs")
    run(a.base,a.output,a.workers,a.start,a.stop,a.pilot,a.rebuild_labels)
