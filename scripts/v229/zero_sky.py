"""Rebuild v2.29 spatial cross-moments from pinned aggregate medians, no graphics."""
import os
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS']:
    os.environ[k]='1'
from pathlib import Path
import argparse, json, hashlib
import numpy as np
import pandas as pd
import healpy as hp

SEED=20261231; DRAWS=10000
def moments(x):
    # x = population sums, (..., 7), n, E21, N21, E22, N22, EE, NN
    d=x[...,0,None]
    c=x[...,5:]/d - (x[...,1:3]/d)*(x[...,3:5]/d)
    return np.concatenate([c,c.sum(-1,keepdims=True)],axis=-1)

def cross(x,y,parent,methods,seed=SEED,draws=DRAWS):
    labels,ib,count=np.unique(parent,return_inverse=True,return_counts=True)
    blocks=len(labels)
    rng=np.random.default_rng(seed)
    bag=rng.multinomial(blocks,np.full(blocks,1./blocks),size=draws)
    values=np.concatenate([np.ones_like(x[...,0,None]),x,y,x*y],axis=-1)
    sums=np.zeros((blocks,len(methods),7));np.add.at(sums,ib,values)
    exact=moments(sums.sum(axis=0))
    reference=((x-x.mean(0))*(y-y.mean(0))).mean(0)
    np.testing.assert_allclose(exact[:,:2],reference,atol=1e-12,rtol=0)
    reps=moments((bag@sums.reshape(blocks,-1)).reshape(draws,len(methods),7))
    loo=moments(sums.sum(axis=0)-sums)
    result=[]
    for j,m in enumerate(methods):
        d=dict(method=m,cells=len(parent),blocks=blocks,effective=len(parent)**2/float(count@count),
               max_share=count.max()/len(parent),seed=seed,draws=draws)
        for i,tag in enumerate(('E','N','trace')):
            s=reps[:,j,i];lo,hi=np.quantile(s,[.025,.975])
            d.update({tag:exact[j,i],tag+'_lo':lo,tag+'_hi':hi,tag+'_nonpositive':(s<=0).sum(),
                      tag+'_min_drop':loo[:,j,i].min(),tag+'_max_drop':loo[:,j,i].max()})
        v=exact[j,2]; d['root']=np.sqrt(v) if v>0 else None
        for tag in ('lo','hi'):
            value=d['trace_'+tag];d['root_'+tag]=np.sqrt(value) if value>0 else None
        for i,tag in enumerate(methods):
            if i==j: continue
            good=(reps[:,j,2]>0)&(reps[:,i,2]>0)
            d['positive_pairs_'+tag]=good.sum()
            if v>0 and exact[i,2]>0:
                d['gain_vs_'+tag]=100*(1-np.sqrt(v/exact[i,2]))
            if good.sum():
                lo,hi=np.quantile(100*(1-np.sqrt(reps[good,j,2]/reps[good,i,2])),[.025,.975])
                d.update({'gain_vs_'+tag+'_lo':lo,'gain_vs_'+tag+'_hi':hi})
        result.append(d)
    return result

def main(root,out):
    assert __debug__
    d=root/'results/summary/v228'
    sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    p=d/'paired_main.json'
    assert json.load((d/'manifest.json').open())['files']['results/summary/v228/paired_main.json']==sha(p)
    q=json.load(p.open())['rows']
    area=pd.read_csv(d/'area/area32.csv.gz').set_index('cell')
    maps={}
    for pop in ['paired','first']:
        data=[]
        for mag in ('21','22'):
            m=q[mag]['map_'+pop]['32']
            df=pd.DataFrame(m['values'],columns=m['columns']).set_index('ring32')
            df.index=df.index.astype(int);assert df.index.is_unique and df.n.min()>=10
            data.append(df.add_suffix(mag))
        a=data[0].join(data[1],how='inner')
        a['nested8']=hp.ring2nest(32,a.index.to_numpy())//16
        a['ring8']=hp.nest2ring(8,a.nested8.to_numpy())
        a['A_multi_opp_deg2']=area.A_multi_opp.reindex(a.index)
        assert a.A_multi_opp_deg2.notna().all()
        maps[pop]=a
    assert len(maps['paired'])==3785 and len(maps['first'])==893
    allrows=[]
    for pop,frame in maps.items():
        methods='XJT' if pop=='paired' else 'JT'
        for matched in (False,True):
            for n in (10,30,50,100):
                a=frame[(frame.n21>=n)&(frame.n22>=n)]
                if matched:
                    other=maps['first' if pop=='paired' else 'paired']
                    a=a.loc[a.index.intersection(other[(other.n21>=n)&(other.n22>=n)].index)]
                if len(a)<10:continue
                cols=lambda m:[k+'_'+axis+m for k in methods for axis in 'EN']
                x,y=[a[cols(m)].values.reshape(len(a),-1,2) for m in ('21','22')]
                res=cross(x,y,a.nested8.to_numpy(),methods)
                for row in res:
                    row.update(pop=pop,matched_cells=matched,threshold=n,n21=int(a.n21.sum()),n22=int(a.n22.sum()))
                    allrows.append(row)
                if n==10:
                    print(pop,matched,len(a),res[-1]['blocks'],[r['root'] for r in res],res[-1].get('gain_vs_X'),res[-1].get('gain_vs_X_lo'),res[-1].get('gain_vs_X_hi'))
                    if pop=='paired' and not matched:
                        assert res[-1]['blocks']==301 and abs(res[-1]['gain_vs_X']-40.86)<.01
    out.mkdir(parents=True,exist_ok=True)
    sky=pd.concat([t.assign(pop=pop) for pop,t in maps.items()])
    sky.to_csv(out/'03_geometry_sky_grid.csv.gz',compression=dict(method='gzip',mtime=0))
    pd.DataFrame(allrows).to_csv(out/'03_geometry_sky_covariance.csv',index=False)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('root',type=Path);a.add_argument('out',type=Path)
    o=a.parse_args();main(o.root,o.out)
