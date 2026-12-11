"""Reconcile unique terminal CPU allocations across the two approved stages."""
from datetime import datetime, timezone
from hashlib import sha256
import json
import os
from pathlib import Path
import runpy
import subprocess

summarize = runpy.run_path(str(Path(__file__).with_name("v26-final-accounting.py")))["summarize"]
base = Path(os.environ["PSCRATCH"])/"deep-proper-motion"
summaries = {}
all_jobs = set()
for stage in ("v2.6", "v2.7"):
    ledger = (base/stage/"private_allocations.txt").read_bytes()
    identifiers = ledger.decode().split()
    if not identifiers or len(identifiers) != len(set(identifiers)) or all_jobs.intersection(identifiers):
        raise ValueError("Duplicate or empty allocation ledger")
    all_jobs.update(identifiers)
    lines = []
    for start in range(0,len(identifiers),100):
        result = subprocess.run(["sacct","-nPX","-j",",".join(identifiers[start:start+100]),
                                 "-o","JobIDRaw,State,ElapsedRaw,AllocTRES"],
                                check=True,text=True,capture_output=True)
        lines.extend(line for line in result.stdout.splitlines() if line.strip())
    summaries[stage] = dict(summarize(lines,set(identifiers)),ledger_sha256=sha256(ledger).hexdigest())
spent = sum(s["cpu_node_hours"] for s in summaries.values())
ceiling = 45.75
receipt = dict(stages=summaries,total_parent_allocations=len(all_jobs),charged_node_hours=spent,
               authorized_node_hours=ceiling,remaining_node_hours=ceiling-spent,within_budget=spent<=ceiling,
               as_of_utc=datetime.now(timezone.utc).isoformat(),
               definition="Unique terminal Slurm parent allocation elapsed seconds × billing TRES / (256 × 3600).")
save = base/"v2.7/public/v27_resource_accounting_summary.json"
temp = save.with_suffix(".part")
temp.write_text(json.dumps(receipt,indent=2)+"\n")
temp.replace(save)
