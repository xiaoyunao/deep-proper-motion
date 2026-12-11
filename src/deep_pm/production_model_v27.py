"""Freeze one model after the registered attempt and only expose a complete release."""
import argparse
import os
from pathlib import Path
import subprocess

from .io import digest,save_json
from .reference_visits_v26 import read


def freeze(base):
    stage=base/"v2.7"
    root=stage/"main-production"
    ledger=stage/"private_final_dcr_allocations.txt"
    ids=ledger.read_text().split()
    if not ids or len(set(ids))!=len(ids):
        raise ValueError("Invalid dedicated DCR ledger")
    result=subprocess.run(["sacct","-nPX","-j",",".join(ids),"-o","JobIDRaw,State,ElapsedRaw,AllocTRES"],
                          text=True,capture_output=True,check=True)
    rows={}
    for line in result.stdout.splitlines():
        job,status,seconds,tres,*_=line.split("|")
        if job not in ids or job in rows:
            raise ValueError("Duplicate or unrelated DCR allocation")
        token=status.split()[0]
        fields=dict(v.split("=",1) for v in tres.split(",") if v)
        if token in {"PENDING","RUNNING","COMPLETING","CONFIGURING","SUSPENDED","REQUEUED"}:
            raise ValueError("The registered DCR evaluation is still active")
        rows[job]=dict(state=token, billed_hours=int(seconds)*int(fields.get("billing",0))/(256*3600))
    if set(rows)!=set(ids):
        raise ValueError("Incomplete terminal accounting")
    charged=sum(x["billed_hours"] for x in rows.values())
    if charged>1.0:
        raise ValueError("DCR ceiling exceeded")
    path=stage/"public/v27_final_dcr_summary.json"
    if not path.exists() and .933333-charged>.12:
        raise ValueError("Recover the incomplete evaluation within the remaining DCR allowance")
    results=read(path) if path.is_file() else {}
    choice=results.get("decision","base")
    if choice not in {"base","physical_dcr"}:
        raise ValueError("Unknown adoption decision")
    reason=("pre-registered evidence" if results and results.get("status")!="inconclusive"
            else "evaluation inconclusive within its allotted budget")
    final= root/"dcr_decision.json"
    record=dict(adopted=choice,reason=reason,final_dcr=digest(path) if path.is_file() else None,
                allocated_experiment_hours=charged,ledger=digest(ledger),
                reference="existing galaxy selection with verified native bad-measurement repair",
                original_dcr_decision="v2.7 historical trial remains frozen")
    if final.exists() and read(final)!=record:
        raise ValueError("Would change an already frozen production model")
    save_json(final,record)
    save_json(stage/"public/v27_production_model_decision_summary.json",record)
    print(choice,charged,reason)


def release(base,reuse_readout_verification=False):
    w=base/"v2.7"
    root=w/"main-production"
    files={k:w/"public"/f"v27_production_{k}_complete_summary.json" for k in ["closure","science","area"]}
    f=root/"closure/receipt.json"
    c=read(f)
    if c["binding"]["scope"]!="complete" or c["summary"]["measured_origins"]!=18110:
        raise ValueError("All registered physical source claims must enter the complete release")
    area=read(files["area"])
    science=read(files["science"])
    closure_sha=digest(f)
    if (science["closure"]!=closure_sha or area["closure"]!=closure_sha
            or science["origins"]!=18110 or area["registered_origins"]!=18110):
        raise ValueError("A release readout belongs to a different scope")
    database=f.with_name("master.duckdb")
    if reuse_readout_verification:
        # The full science readout verifies the exact database SHA before opening
        # it read-only. Recover only a publication step interrupted after that
        # readout, with the identical closed file and its signed scope.
        metadata=database.stat()
        receipt_time=f.stat().st_mtime_ns
        projection=read(database.parent/"science-readback/inputs.json")
        if (projection["closure"]!=closure_sha or not area["source_closure_bound"]
                or metadata.st_size!=c["summary"]["database_bytes"]
                or max(metadata.st_mtime_ns,metadata.st_ctime_ns)>receipt_time
                or files["science"].stat().st_mtime_ns<receipt_time
                or database.with_suffix(".duckdb.wal").exists()):
            raise ValueError("Cannot reuse the full scientific readout's master verification")
    elif digest(database)!=c["duckdb_sha"]:
        raise ValueError("Changed closed master")
    target=root/"master_catalogue.json"
    record=dict(database=str(database.relative_to(base)),definition="SELECT * FROM master",
                database_sha=c["duckdb_sha"],reference=digest(root/"adopted_reference.json"),
                decision=digest(root/"dcr_decision.json"),outputs={k:digest(v) for k,v in files.items()},
                sources=c["summary"]["master"])
    if target.exists() and read(target)!=record:
        raise ValueError("An existing public-version pointer needs a new release")
    save_json(target,record)
    save_json(w/"public/v27_production_release_summary.json",dict(
        record,origins=c["summary"]["measured_origins"],database_bytes=c["summary"]["database_bytes"],
        integrity="Full master SHA verified by the signed scientific readout" if reuse_readout_verification
        else "Full master SHA verified during publication"))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("command",choices=["freeze","release"])
    p.add_argument("--reuse-readout-verification",action="store_true",
                   help="Recover publication metadata from the signed complete readout")
    a=p.parse_args()
    if a.reuse_readout_verification and a.command!="release":
        p.error("Readout verification applies only to release")
    base=Path(os.environ["PSCRATCH"])/"deep-proper-motion"
    if a.command=="freeze":
        freeze(base)
    else:
        release(base,reuse_readout_verification=a.reuse_readout_verification)
