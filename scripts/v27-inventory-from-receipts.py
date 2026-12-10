"""Publish stage counts from terminal receipt metadata, without scanning scientific tables."""
from collections import Counter
from hashlib import sha256
import json
import os
from pathlib import Path


def read(path):
    raw=path.read_bytes()
    return json.loads(raw),sha256(raw).hexdigest()


def save(path,value):
    part=path.with_suffix(".part")
    part.write_text(json.dumps(value,indent=2,allow_nan=False)+"\n")
    part.replace(path)


def run(base):
    stage=base/"v2.7"
    production=stage/"main-production"
    plan,registry_sha=read(base/"v2.4/joint/registration/private_full_coordinate_plan.json")
    _,model=read(production/"dcr_decision.json")
    reference,ref_sha=read(production/"adopted_reference.json")
    if reference["decision"]!=model:
        raise ValueError("The terminal inventory requires the one adopted reference")
    accounting,account_sha=read(stage/"public/v27_resource_accounting_summary.json")
    for label in ("v2.6","v2.7"):
        current=(base/label/"private_allocations.txt").read_bytes()
        if sha256(current).hexdigest()!=accounting["stages"][label]["ledger_sha256"]:
            raise ValueError("Reconcile terminal allocations before freezing the receipt inventory")
    markers={p.stem:p for p in (production/"origins").glob("*.json")}
    names={e["core"] for e in plan["cores"]}
    if not markers.keys()<=names or len(names)!=len(plan["cores"]):
        raise ValueError("Receipt identities do not belong to the registered footprint")
    claims=Counter()
    statuses=Counter()
    missing_sizes=Counter()
    ready={}
    missing=[]
    for index,e in enumerate(plan["cores"]):
        core=e["core"]
        if core in markers:
            row,checksum=read(markers[core])
            if row["origin"]!=core or row["model"]!=model:
                raise ValueError("An origin claim uses the wrong physical identity or adopted model")
            ready[core]=checksum
            claims.update({k:row[k] for k in ("records","detections","output_bytes","unknown_r_finite")})
            statuses.update(row["counts"])
            continue
        size=(Path(e["source"])/"detections.csv").stat().st_size
        missing.append(dict(index=index,core=core,normalized_input_bytes=size))
        gib=size/2**30
        label="at_most_1" if gib<=1 else "1_to_2" if gib<=2 else "2_to_5" if gib<=5 else "over_5"
        missing_sizes[label]+=1
    manifest=production/"terminal_source_inventory.json"
    save(manifest,dict(registry=registry_sha,reference=ref_sha,model=model,accounting=account_sha,
                       signed_origins=ready,remaining=missing))
    result=dict(snapshot_origins=len(ready),registered_origins=len(names),remaining_origins=len(missing),
                claim_rows=dict(claims),source_status=dict(statuses),missing_normalized_csv_GiB=dict(missing_sizes),
                largest_missing_input_bytes=sorted((r["normalized_input_bytes"] for r in missing),reverse=True)[:8],
                charged_node_hours=accounting["charged_node_hours"],reference=ref_sha,
                inventory=sha256(manifest.read_bytes()).hexdigest(),
                scope="Signed origin claims after the latest accounted wave. Counts precede global identity closure.")
    save(stage/"public/v27_production_terminal_inventory_summary.json",result)
    print(json.dumps(result))


if __name__=="__main__":
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
