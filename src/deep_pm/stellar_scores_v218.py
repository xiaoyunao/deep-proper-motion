"""Boundary diagnostic only. No new noise parameters or PM fitting."""
import os
from pathlib import Path
import numpy as np
import pandas as pd
from .stellar_floor_v218 import MEDIAN,_evidence,clean
from .io import digest,save_json,read_summary


def triples(f):
    """Fix the first measurement A. Replace B with the same filter on another night."""
    raw=f[['sid','group','kind','night']].copy()
    raw['key']=pd.util.hash_pandas_object(raw[['sid','group']],index=False)
    ids=raw.sort_values(['key','group']).drop_duplicates(['sid','group']).index.to_numpy()
    ordered=ids[np.argsort(f.sid.to_numpy()[ids],kind='stable')]
    sid,band,night=[pd.factorize(f[k])[0] for k in ('sid','kind','night')]
    inst=pd.factorize(f.kind.str.split('/').str[0])[0]
    found={'same_band':[],'different_bands':[]}
    for ix in np.split(ordered,np.flatnonzero(np.diff(sid[ordered]))+1):
        by_filter={}
        by_night={}
        for z in ix:
            by_filter.setdefault(band[z],{}).setdefault(night[z],z)
            by_night.setdefault((inst[z],night[z]),[]).append(z)
        hit=set()
        for b in ix:
            dates=by_filter[band[b]]
            if len(dates)<2:continue
            c=next(z for key,z in dates.items() if key!=night[b])
            for a in by_night[inst[b],night[b]]:
                if a==b:continue
                key='same_band' if band[b]==band[a] else 'different_bands'
                if key not in hit:
                    found[key].append((a,b,c))
                    hit.add(key)
            if len(hit)==2:break
    return {k:np.asarray(v,dtype=int).reshape(-1,3) for k,v in found.items()}


def compare(f,ix):
    a,b,c=ix.T
    labels,groups=pd.factorize(f.origin.iloc[a])
    out=dict(stars=len(a),origins=len(groups))
    if len(ix)<10:return out
    ids=f.sid.to_numpy()
    assert np.array_equal(ids[a],ids[b]) and np.array_equal(ids[b],ids[c])
    values=[]
    for k,p in [('same',b),('other',c)]:
        y,v,_=_evidence(f,(a,p))
        z=np.abs(y)/np.sqrt(v)
        width=np.median(z)/MEDIAN
        values.append(z)
        out[k]=dict(abs_mas=np.median(abs(y),axis=0),abs_model_mas=np.median(np.sqrt(v),axis=0)*MEDIAN,
                    width=width,axis=np.median(z,axis=0)/MEDIAN)
    out['diff']=out['other']['width']-out['same']['width']
    if len(groups)>=5:
        rng=np.random.default_rng(218)
        n=len(groups)
        delta=[]
        for w in rng.multinomial(n,np.full(n,1./n),size=240):
            sample=np.repeat(np.arange(len(labels)),w[labels])
            delta.append((np.median(values[1][sample])-np.median(values[0][sample]))/MEDIAN)
        out['ci']=np.percentile(delta,[2.5,97.5])
    return out


def run():
    assert os.environ['SLURM_JOB_ID']
    root=Path(os.environ['PSCRATCH'])/'deep-proper-motion/v2.18'
    result=dict(code=digest(Path(__file__)),readout='after dev floor boundary; unchanged forecasts',
                metric='median(abs(delta)/sqrt(floorless_variance))/0.67449, other minus same, 240 origin draws',
                stages={})
    for stage in ['dev','new','fresh','extra']:
        name=root/f'private_{stage}_visits.parquet'
        sha=digest(name)
        assert sha==read_summary(root/f'audit_{stage}.json')['sha'][1]
        f=pd.read_parquet(name,filters=[('kind','!=','APO/r')],use_threads=False)
        f=f[f.pointlike.eq(True)&f.r.lt(21)].reset_index(drop=True)
        result['stages'][stage]=dict(sha=sha,**{k:compare(f,v) for k,v in triples(f).items()})
        print('triples',stage,len(f),flush=True)
        del f
    save_json(root/'sensitivity.json',clean(result))


if __name__=='__main__':run()
