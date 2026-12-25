"""Run release checks in fresh processes. Stop on failed signatures or altered inputs."""
import os
from pathlib import Path
import subprocess
import sys
from .stellar_graph_v214 import V,B,digest,read_summary
from .stellar_inventory_v213 import BASE
def child(phase):
    subprocess.run([sys.executable,'-um','deep_pm.stellar_'+phase+'_v214'],check=True)
if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    assert digest(B/'v2.12/release.json')==BASE
    if not all((V/(k+'.json')).is_file() for k in ['U','GAH']):
        child('graph')
    elif not (V/'support.json').is_file():
        child('support')
    assert max(read_summary(V/'agreement.json')['max_mas'])<1.e-4
    for m in ['GAH','U']:
        t=read_summary(V/(m+'.json'))
        peak=max(a[k]['final_step_mas'] for a in t['stats'] for k in a)
        print(m,t['components'],t['groups'],'max last step',peak,flush=True)
        if peak>.1:raise ArithmeticError('unresolved reference group')
    if not (V/'science.json').exists():child('final')
    assert digest(V/'lock.json')==read_summary(V/'science.json')['lock']
    assert digest(B/'v2.12/release.json')==BASE
    print('validation complete',flush=True)
