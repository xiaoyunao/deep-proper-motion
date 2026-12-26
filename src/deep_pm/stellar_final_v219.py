"""One sealed T readout plus the de-identified empirical error tables."""
from pathlib import Path
import sys,os
import pandas as pd
import numpy as np
from . import stellar_batch_v219 as batch, stellar_errors_v219 as errors
from . import stellar_field_v218 as field, stellar_faint_v218 as faint, stellar_replay_v219 as fit
from .io import digest,read_summary,save_json
from .unified_model_v212 import clean

D=fit.D


def delete_influence(g):
    out={}
    if len(g)<10:return out
    def stat(f):
        y=f[['Je','Jn','Te','Tn']].to_numpy().reshape(-1,2,2)
        r=np.linalg.norm(y,axis=2)
        p=np.percentile(r,68,axis=0)
        return np.r_[np.median(y,axis=0).ravel(),p[1]/p[0]-1,np.diff((r>20).mean(0))]
    full=stat(g)
    for key in faint.GROUPS:
        if g[key].nunique()<2:continue
        values=np.array([stat(g[g[key].ne(k)]) for k in g[key].unique()])
        out[key]={'max':np.max(abs(values-full),axis=0),'n':len(values)}
    return out


def seal_readout():
    """Do not select or train on any outcome."""
    p=D/'private_seal.parquet'
    assert digest(p)==read_summary(D/'replay_seal.json')['sha']
    f=pd.read_parquet(p)
    out={'input':digest(p),'code':digest(Path(__file__)),'all':faint.run(f,'seal'),
         'novel':faint.run(f[f.indep],'both'),'influence':{},'source':{},'fractions':{}}
    for name,g in f.groupby('sample'):
        if name=='test':continue
        rows=out['influence'][name]={}
        for key in ('21','22','22b','23') if name!='held' else ['all']:
            a=g if key=='all' else g[g.r.between(*faint.BINS[key],inclusive='left')]
            rows[key]={'all':delete_influence(a),'both':delete_influence(a[a.indep])}
        out['fractions'][name]={k:faint._raw(v,False) for k,v in g.groupby('family')}
        if name=='GPS1+':
            out['source']={k:{label:faint._raw(v[v.r.between(*bounds,inclusive='left')],False)
                             for label,bounds in faint.BINS.items()} for k,v in g.groupby('input',dropna=False)}
    from . import stellar_groups_v219 as sp
    both=f[f.indep & f['sample'].isin(['QSO','held'])]
    out['both_spatial']=sp.run('both',both,read_summary(D/'groups_dev.json')) if len(both) else {}
    h=D/'private_history.parquet'
    assert digest(h)==read_summary(D/'history.json')['sha']
    strict=pd.read_parquet(h)
    if not np.array_equal(f.indep.to_numpy(),strict.loc[f.sid,'indep'].to_numpy()):
        out['all_pilots']=faint.run(f[f.sid.isin(strict.index[strict.indep])],'all_pilots')
    else:out['all_pilots']='same as novel'
    out['eligibility']={role:g.groupby(['family','component']).size().rename('count').reset_index().to_dict('records')
                        for role,g in f.groupby('sample')}
    save_json(D/'terminal.json',clean(out))
    import json
    series={}
    for name in ('QSO','GPS1+','HLC'):
        q=f[f['sample'].eq(name)]
        series[name]=faint.metrics.frame_density(q,'JT')
        q=q[q.r.between(20.,23.5,inclusive='left')]
        series[name]['groups']=[q[k].nunique() for k in faint.GROUPS]
    (D/'density.json').write_text(json.dumps(clean(series),allow_nan=False))


def prep():
    field.D=D
    field.run()


def one(action):
    if action=='prep':prep()
    elif action=='fit':fit.replay('seal')
    elif action=='groups':batch.groups('seal')
    elif action=='terminal':seal_readout()
    elif action=='camera':errors.camera()
    elif action=='history':
        from . import stellar_history_v219 as history
        history.run()
    else:errors.report(action)


def execute(keys):
    jobs=[batch.call(one,s) for s in keys]
    for p in jobs:p.join()
    assert all(p.exitcode==0 for p in jobs)


if __name__=='__main__':
    assert os.environ['SLURM_JOB_ID'] and digest(fit.B/'v2.12/release.json')==fit.old.BASE
    for key in sys.argv[1:]:
        if key=='audit':execute(['history',*fit.archive.ROOTS,'camera'])
        elif key=='p1':execute([*fit.archive.ROOTS,'camera'])
        elif key=='open':
            execute(['prep'])
            execute(['fit'])
            execute(['terminal','groups'])
        else:execute([key])
