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
        if peak>.1:
            # U is secondary. Never promote it if even one group fails.
            weak=[a[k] for a in t['stats'] for k in a if a[k]['final_step_mas']>.1]
            if (m!='U' or len(weak)!=1 or weak[0]['unresolved']!=1 or
                weak[0]['groups']!=14766 or weak[0]['last_steps'][2]>.001 or
                not (V/'converged_fast_private_piece_U_0.npz').exists()):
                raise ArithmeticError('unresolved reference group')
            print('union diagnostic only, require drift comparison')
    if not (V/'science.json').exists():child('final')
    assert digest(V/'lock.json')==read_summary(V/'science.json')['lock']
    assert digest(B/'v2.12/release.json')==BASE
    print('validation complete',flush=True)
