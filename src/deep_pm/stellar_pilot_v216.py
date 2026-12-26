"""Share a single allocation among independent branches. No resubmission loop."""
import os,sys,subprocess
from pathlib import Path
D=Path(os.environ['PSCRATCH'])/'deep-proper-motion'/'v2.16'

def launch(stage,*args):
    print('starting',stage,*args,flush=True)
    return subprocess.Popen([sys.executable,'-um',f'deep_pm.stellar_{stage}_v216',*args])
def run():
    a=launch('edges') if not (D/'edges.json').exists() else None
    b=launch('solve','dev')
    if int(os.environ['SLURM_CPUS_PER_TASK'])<=128:
        # Cap peak memory on a half-node. The two full reference loads never overlap.
        b.wait()
    c=launch('solve','new') if (D/'intake.json').is_file() else None
    if not b.wait() and not (D/'dev_fit.json').exists():b=launch('early','dev')
    result=[b.wait()]
    if not result[0] and not (D/'summary_dev.json').exists():
        result.append(launch('readout','dev').wait())
    for p in [a,c]:
        if p:result.append(p.wait())
    print('finished',result,flush=True)
    if any(result):raise SystemExit(1)
if __name__=='__main__':run()
