"""Publish terminal parent-allocation charges for the v2.6 science report."""
from collections import Counter
from datetime import datetime, timezone
from hashlib import sha256
from pathlib import Path
import fcntl
import json
import os
import subprocess


def summarize(lines, registered):
    seen=set()
    counts=Counter()
    seconds=Counter()
    for line in lines:
        job,state,raw,tres=line.strip().split("|")[:4]
        state=state.split()[0]
        if job not in registered or job in seen:
            raise ValueError("Unregistered or duplicate parent")
        if state not in {"COMPLETED","CANCELLED","TIMEOUT","FAILED","OUT_OF_MEMORY",
                         "NODE_FAIL","DEADLINE","PREEMPTED","BOOT_FAIL","REVOKED"}:
            raise ValueError(f"Allocation is not terminal: {state}")
        fields=dict(t.split("=",1) for t in tres.split(",") if t)
        elapsed=int(raw)
        if elapsed and "billing" not in fields:
            raise ValueError("No measured billing factor for elapsed allocation")
        seconds[state]+=elapsed*int(fields.get("billing",0))
        counts[state]+=1
        seen.add(job)
    if seen!=registered:
        raise ValueError("Incomplete parent allocation history")
    scale=256*3600
    charged=sum(seconds.values())
    return dict(parent_count=len(seen),billing_seconds=charged,cpu_node_hours=charged/scale,
                by_state={s:dict(parents=counts[s],billing_seconds=n,cpu_node_hours=n/scale)
                          for s,n in sorted(seconds.items())},
                node_billing_units=256,authorized_node_hours=40,within_budget=charged<=40*scale)


def main():
    work=Path(os.environ["PSCRATCH"])/"deep-proper-motion/v2.6"
    with (work/"private_dispatch.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        ledger=(work/"private_allocations.txt").read_bytes()
        jobs=ledger.decode().split()
        if len(jobs)!=len(set(jobs)) or not jobs or not all(j.isdecimal() for j in jobs):
            raise ValueError("Invalid signed-stage allocation list")
        lines=[]
        for i in range(0,len(jobs),100):
            result=subprocess.run(["sacct","-nPX","-j",",".join(jobs[i:i+100]),"-o",
                                   "JobIDRaw,State,ElapsedRaw,AllocTRES"],check=True,text=True,capture_output=True)
            lines.extend(line for line in result.stdout.splitlines() if line.strip())
        summary=summarize(lines,set(jobs))
        summary.update(ledger_sha256=sha256(ledger).hexdigest(),
                       as_of_utc=datetime.now(timezone.utc).isoformat(),
                       definition="Sum over unique parent allocations of ElapsedRaw times AllocTRES.billing, divided by 256 times 3600. Job steps are already included in the parent allocation.")
        dest=work/"public/v26_resource_accounting_summary.json"
        temp=dest.with_suffix(".part")
        temp.write_text(json.dumps(summary,indent=2)+"\n")
        temp.replace(dest)


if __name__=="__main__":
    main()
