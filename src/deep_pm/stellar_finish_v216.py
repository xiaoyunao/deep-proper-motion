"""A private stage with one import and one J initialization, no automatic retry."""
import os,sys,time
from pathlib import Path
from . import stellar_solve_v216 as network,stellar_early_v216 as early,stellar_readout_v216 as readout
from . import stellar_diagnosis_v216 as checks, stellar_proof_v216 as proof
from .stellar_design_v216 import D,B,digest,BASE,read_summary

def child(fn,*args):
    # Fork before any local BLAS or Arrow worker pool is launched in the parent.
    sys.stdout.flush()
    pid=os.fork()
    if pid==0:
        import traceback
        try:fn(*args)
        except Exception:
            traceback.print_exc()
            os._exit(1)
        sys.stdout.flush()
        os._exit(0)
    return pid

def stage(s):
    assert s in ('dev','new')
    assert digest(B/'v2.12/release.json')==BASE and os.getenv('SLURM_JOB_ID')
    if s=='new':
        assert (D/'training.json').exists() and (D/'summary_dev.json').exists()
    if not (D/(s+'_net.json')).exists():
        if os.waitpid(child(network.run,s),0)[1]:raise RuntimeError('network')
    check=child(proof.run) if not (D/'proof.json').exists() else None
    if not (D/(s+'_fit.json')).exists():
        if os.waitpid(child(early.run,s),0)[1]:raise RuntimeError('tracks')
    if check is not None:print('proof',os.waitpid(check,0)[1],flush=True)
    if not (D/(s+'_fit.json')).is_file():raise RuntimeError('no signed results')
    def measure():
        checks.prod.setup(B)
        checks.run(s)
        if s=='new':
            # The early/late CI labels and the component quantiles have different units.
            # Supply the latter on a separate, explicitly named sheet for development.
            tab=early.pd.read_parquet(D/'private_dev_fit.parquet')
            assert digest(D/'private_dev_fit.parquet')==read_summary(D/'dev_fit.json')['sha']
            g=readout.primary(tab)
            q=g[g['sample']=='QSO']
            arms={k:readout.mechanism(t,False) for k,t in [('all',g),('QSO',q),
                ('21',q[q.r.between(21,22,inclusive='left')]),('22',q[q.r.between(22,23,inclusive='left')])]}
            early.save_json(D/'arms.json',early.clean(arms))
    c=child(measure)
    if not (D/('summary_'+s+'.json')).is_file():readout.run(s)
    if os.waitpid(c,0)[1]:raise RuntimeError('diagnostics')
    print('completed',s,flush=True)
if __name__=='__main__':stage(sys.argv[1])
