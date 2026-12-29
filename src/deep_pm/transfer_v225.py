"""Fixed denominators, including off-field groups without ring support."""
import numpy as np
import pandas as pd
from .lock_v225 import B,A,read_summary
from .verifycluster_v224 import _weights
def transfer(f,v,s):
    cl=f[f.use.eq('cluster')].copy()
    g=pd.read_parquet(B/'v2.23/private_cluster_check.parquet').set_index('physical_id').loc[cl.physical_id]
    weights=_weights(g)
    m=v[v.sid.isin(cl.sid)].copy()
    a=sorted(m.group[m.sd].unique())
    b=sorted(m.group[~m.sd].unique())
    assert (len(a),len(b))==(6,19)
    old=read_summary(A/'public/cluster.json')['groups']
    out=[]
    for i,label in enumerate(a+b):
        data=m[m.group==label]
        w=cl.set_index('sid').index.get_indexer(data.sid)
        h=data[['hee','hen','hne','hnn']].values.reshape(-1,2,2)
        d=data[['me','mn']].values+data.sd.values[:,None]*data[['te','tn']].values
        x=-np.einsum('nij,nj->ni',h,d)
        projections={k:W[:,w]@x for k,W in weights.items()}
        y=g.iloc[w]
        lost=[]
        for faint in (False,True):
            use=(y.on & (y.faint==faint)).values
            num=m[m.sd.eq(i<len(a))].groupby('sid').size().reindex(data.sid).values
            lost.append([int(use.sum()),int(((num==1)&use).sum())])
        out.append(dict(band=data.kind.iat[0],n=len(data),on=int(y.on.sum()),off=int((~y.on).sum()),
                        hits_losses=lost,projection=projections))
    assert out[1]['hits_losses'][0][1]==old['S2']['bright']['lost']
    assert out[1]['hits_losses'][1][1]==old['S2']['faint']['lost']
    return out
