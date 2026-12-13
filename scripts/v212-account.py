"""Read live Slurm accounting for the exact stage allocation ledger."""
from argparse import ArgumentParser
from decimal import Decimal
import json
from pathlib import Path
import re
import subprocess

from deep_pm.io import save_json


def main(repo,host,project,terminal):
    if not re.fullmatch(r"[a-zA-Z0-9_.@-]+",host) or not re.fullmatch(r"/[a-zA-Z0-9_./-]+",project) or ".." in Path(project).parts:
        raise ValueError("Invalid host or project directory")
    def remote(command):
        return subprocess.check_output(["ssh","-o","BatchMode=yes","-o","ControlPath=/tmp/dpm211-%C",host,command],text=True)
    production=remote("cat "+project+"/v2.12/production/private_allocations.txt").split()
    ids=remote("cat "+project+"/v2.12/private_allocations.txt").split()
    ids+=production
    if not ids or len(ids)!=len(set(ids)) or not all(i.isdecimal() for i in ids):
        raise ValueError("Invalid private stage ledger")
    output=remote("sacct -nPX -j "+",".join(ids)+" -o JobIDRaw,JobName,State,ElapsedRaw,AllocTRES,TimelimitRaw")
    previous=Decimal("59.649370659722222")
    actual=Decimal(0)
    cond=Decimal(0)
    pending=Decimal(0)
    final={"COMPLETED","FAILED","OUT_OF_MEMORY","TIMEOUT","CANCELLED","NODE_FAIL","PREEMPTED"}
    rows=[]
    for line in output.splitlines():
        jid,name,state,elapsed,tres,limit=line.split("|")
        if jid not in ids: continue
        if not name.startswith("dpm212-"): raise ValueError("Different project allocation")
        state=state.split()[0]
        allocation=re.search(r"(?:^|,)billing=(\d+)(?:,|$)",tres)
        billed=int(allocation.group(1)) if allocation else 0
        if int(elapsed)>0 and billed==0: raise ValueError("Missing actual billing units")
        cost=Decimal(int(elapsed)*billed)/921600
        if jid in production:cond+=cost
        else: actual+=cost
        if state not in final:
            pending+=max(Decimal(0),Decimal(int(limit)*(billed or 256))/15360-cost)
        rows.append(dict(job=jid,work=name[len("dpm212-"):],state=state,seconds=int(elapsed),
                         allocated_billing_units=billed,billed_hours=float(cost)))
    if len(rows)!=len(ids) or {r["job"] for r in rows}!=set(ids): raise ValueError("Incomplete sacct parent records")
    if terminal and any(r["state"] not in final for r in rows): raise ValueError("Still-active allocations")
    assert cond<=24 and actual<=Decimal("10.084203559027777")
    result=dict(historical_billed_hours=float(previous),historical_parent_allocations=323,regular_stage_cap=24,
                conditional_cap=24,conditional_used=float(cond),new_hours=float(actual),regular_remaining=float(Decimal("10.084203559027777")-actual),stage_hours=float(actual+Decimal("13.915796440972223")),cumulative_hours=float(previous+actual+cond),
                queued_or_running_remaining_upper=float(pending),allocations=rows,
                method="Unique parent allocations, elapsed seconds × Slurm AllocTRES billing / (256 × 3600). Conditional allowance excluded from regular spending.")
    if terminal:
        save_json(repo/"results/summary/v212_resource_final.json",result)
    print(json.dumps({k:v for k,v in result.items() if k!="allocations"},indent=2))


if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("repo",type=Path)
    p.add_argument("host")
    p.add_argument("project")
    p.add_argument("--terminal",action="store_true")
    a=p.parse_args()
    main(a.repo,a.host,a.project,a.terminal)
