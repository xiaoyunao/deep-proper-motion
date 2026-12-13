"""One fresh paired evaluation. Use identical medians for selection and confirmation."""
from pathlib import Path
import os
import numpy as np
import pandas as pd
from .io import read_summary,digest,save_json
from .closure_pilot_v210 import score
from .chromatic_endpoints_v29 import endpoint,quantile,stats
from .production_science_v27 import density
from .closure_readout_v210 import sky

def measures(x):
    w=np.ones(len(x))
    y=stats(x,w)
    return dict(n=len(x),median=[quantile(col,w) for col in x.T],nmad=y[2:4],p68=y[4],tail=y[5])

def details(f,label):
    rows=[]
    for lo,hi in [(21,22),(22,23),(23,23.5)]:
        g=f[(f.refmag>=lo)&(f.refmag<hi)]
        if not len(g):continue
        o=g[['basee','basen']].to_numpy()
        n=g[[label+'e',label+'n']].to_numpy()
        r=g[['frame_e','frame_n']].to_numpy()
        d=g[[label+'_pred_e',label+'_pred_n']].to_numpy()-r
        u=abs(o)/g[['base_se_e','base_se_n']].to_numpy()
        v=abs(n)/g[['se_e','se_n']].to_numpy()
        rows.append(dict(mag=lo,n=len(g),ok=g.ok.sum(),base=measures(o),trial=measures(n),
          runs=g.run.nunique(),nights=g.night.nunique(),sky=g.cell.nunique(),span=np.percentile(g.span,[16,50,84]),
          direct_linear=np.percentile(d,[16,50,84],axis=0),frame_linear=np.percentile(r,[16,50,84],axis=0),
          refit=np.percentile(n-o,[16,50,84],axis=0),cov_cross=np.percentile(g[['cross_e','cross_n']],[16,50,84],axis=0),
          coverage=[[(z<=k).mean(0) for k in [1,2]] for z in (u,v)]))
    return rows

def run(b):
    w=b/'v2.10'
    sel=digest(w/'selection.json')
    label=read_summary(w/'selection.json')['choice']
    diag=read_summary(w/'diagnostics.json')
    proof=read_summary(w/'paired.json')
    assert diag['selection']==sel==proof['selection'] and proof['sha']==digest(w/'private_result.parquet')
    q=pd.read_parquet(w/'private_result.parquet')
    assert q.physical_id.is_unique and q.role.eq('fresh').all()
    q=q[(q.refmag>=21)&(q.refmag<23.5)].reset_index(drop=True)
    d=endpoint(q,label,48)
    d.pop('passed')
    d.pop('by_mag')
    d.update(paired=proof,geometry=diag['passed'],diagnostic=digest(w/'diagnostics.json'),
         visits=len(q),choice=label,linear_error=np.percentile(q[label+'_linear_error'],[50,95,99]),
         se_check=np.percentile(q.draw_change,[50,95]),graph=digest(w/'response.json'))
    d['bias_gate']=bool(d.get('change',1)<0 and d['upper'][0]<0)
    d['protections']=bool('upper' in d and np.all(d['upper'][1:]<=np.tile([.1,.1,.05,.05,.05,.002],2)))
    d['paired_pass']=d['bias_gate'] and d['geometry'] and d['protections']
    region=(q.ra<30)&(q.dec>=30)&(q.dec<50)
    groups={'all':q,'inside':q[q.zone==3],'field':q[region],'complement':q[~region],
          'reserved_cell':q[q.test_sky],'reserved_night':q[q.test_group],
          'both':q[q.test_group&q.test_sky],'short':q[q.span<10],'long':q[q.span>=10]}
    groups.update({'instrument_'+str(k):g for k,g in q.groupby('primary_instrument') if len(g)>=100})
    d['subsets']={name:dict(n=len(g),amplitudes=[score(g,k) for k in ('base',label)],rows=details(g,label))
          for name,g in groups.items() if len(g)}
    d['cells']=[]
    for cell,g in q[q.ok & (q.refmag<23)].groupby('cell'):
        if len(g)<20:continue
        rng=np.random.default_rng(int(cell)+210)
        z=g[['basee','basen',label+'e',label+'n']].to_numpy()
        blocks={}
        for tag in ['run','night']:
            ii=pd.factorize(g[tag].fillna('none'))[0]
            vals=[]
            for j in range(199):
                weight=rng.exponential(size=ii.max()+1)[ii]
                m=np.array([quantile(t,weight) for t in z.T])
                vals.append(m[2:]-m[:2])
            blocks[tag]=np.percentile(vals,[2.5,97.5],axis=0)
        d['cells'].append(dict(cell=cell,n=len(g),median=[quantile(t,np.ones(len(t))) for t in z.T],bounds=blocks))
    print('gate',d['paired_pass'],d.get('field'),d.get('upper'),flush=True)
    save_json(w/'decision.json',d)

if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
