"""Independent private-pair readback on the compute node. No new fit."""
import os
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm
import groups as g
assert os.getenv('SLURM_JOB_ID') and __debug__
root=Path(os.environ['v'])/'clusters'
public=root.parent/'public/clusters'
manifest=g.read(root/'seal.json')
receipt=g.read(root/'readout.json')
assert receipt['seal']==g.sha(root/'seal.json')
for filename,entry in receipt['files'].items():assert g.sha(public/filename)==entry['sha256']
delta=pd.read_csv(public/'paired.csv')
gate=pd.read_csv(public/'gates.csv')
net=pd.read_csv(public/'motion.csv')
ngc=pd.read_csv(public/'ngc_contrast.csv')
baseline=Path(__file__).parent/'frozen/results/plot_data/v229'
old=pd.read_csv(baseline/'04_clusters_gates.csv')
oldpm=pd.read_csv(baseline/'04_clusters_motion.csv')
tested=[]
worst=0.
def check(row,t,w,center):
    global worst
    # v228 check uses a separate tangent map and direct covariance loops.
    x,a,b=g.conditional(t,w,center)
    for keys,expected in [(['T_E','T_N'],x),
          (['independent_EE','independent_EN','independent_NN'],a[np.triu_indices(2)]),
          (['shared_EE','shared_EN','shared_NN'],b[np.triu_indices(2)])]:
        value=row[keys].to_numpy(float)
        np.testing.assert_allclose(value,expected,atol=1e-8,rtol=1e-9)
        worst=max(worst,float(abs(value-expected).max()))
    tested.append(len(t))
def get(m,**where):
    for key,val in where.items():m=m.loc[m[key]==val]
    assert len(m)==1,(where,len(m))
    return m.iloc[0]
for k,r in manifest['records'].items():
    d=r['meta']
    c=d['cluster']
    path=root/('arm_'+k+'.parquet')
    assert g.sha(path)==r['hash']
    t=pd.read_parquet(path)
    grid=g.load('private_cut_%02d.parquet'%d['origin'],columns='physical_id ra dec E N cov response'.split())
    t=t.merge(grid,on='physical_id',validate='one_to_one')
    if k=='ngc':layers={'bright':~t.faint,'faint':t.faint}
    else:layers={'native':pd.Series(True,index=t.index),'common':t.common,'point':t.common&t.pointlike}
    for tag,mask in layers.items():
        p=t[mask].reset_index(drop=True)
        base=dict(cluster=c,layer=tag)
        on=p.on.to_numpy(bool)
        weights={}
        for arm,q in [('old',p.off.to_numpy(bool)),('new',(~p.on&~p.off).to_numpy(bool))]:
            alpha=d['area']['on'][1]/d['area'][arm][1]
            u=np.where(on,1.,np.where(q,-alpha,0.))
            z=u.sum()/np.sqrt(u@u)
            row=get(gate,**base,side=arm)
            assert row.n_on==sum(on) and row.n_off==sum(q)
            np.testing.assert_allclose([row.net_n,row.Z],[u.sum(),z],atol=1e-9)
            assert bool(row.passed)==(sum(on)>=30 and sum(q)>0 and z>4 and
                    min(d['area'][a][1]/d['area'][a][0] for a in ('on',arm))>=.5)
            if arm=='old' and k!='ngc':
                ref=get(old,**base)
                for col in ('n_on','n_off','net_n','Z','passed'):
                    np.testing.assert_allclose(row[col],ref[col],atol=1e-8)
            if row.passed:weights[arm]=u/u.sum()
        table=net[(net.cluster==c)&(net.layer==tag)]
        if table.empty:continue
        u=get(net,**base,model='net_old')
        if k!='ngc':
            anchor=get(oldpm,**base,variant='net')
            np.testing.assert_allclose([u.T_E,u.T_N],[anchor.T_E,anchor.T_N],atol=1e-8)
        if 'new' in weights:
            check(get(delta,**base,comparison='new_minus_old'),p,weights['new']-weights['old'],d['center'])
    if k=='ngc':
        bright=(t.on&~t.faint).to_numpy()
        faint=(t.on&t.faint).to_numpy()
        out=np.zeros((2,len(t)))
        for s in range(8):
            ii=(t.stratum==s).to_numpy()
            n,m=(bright&ii).sum(),(faint&ii).sum()
            if min(n,m)>0:
                out[0,bright&ii]=min(n,m)/n
                out[1,faint&ii]=min(n,m)/m
        out/=out.sum(axis=1)[:,None]
        check(get(ngc,model='matched1',arm='faint_minus_bright'),t,out[1]-out[0],d['center'])
        for arm in ('new','old'):
            if not ngc.model.eq(arm).any():continue
            sel=t.off if arm=='old' else ~(t.on|t.off)
            beta=d['area']['on'][1]/d['area'][arm][1]
            w=np.array([~t.faint,t.faint])*np.where(t.on,1.,np.where(sel,-beta,0.))
            w/=w.sum(axis=1)[:,None]
            check(get(ngc,model=arm,arm='faint_minus_bright'),t,w[1]-w[0],d['center'])
assert tested
g.save(public/'verification.json',dict(implementation='independent tangent and direct draw contraction',
       readout=receipt['code'],checker=g.sha(__file__),gate_checks=len(gate),
       private_contrasts=len(tested),largest_absolute_discrepancy=worst,release=g.PIN))
print('clusters OK',len(tested),worst,flush=True)
