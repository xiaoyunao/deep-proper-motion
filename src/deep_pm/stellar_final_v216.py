"""Secondary whole-scan/whole-night transfer check. Signed visits, no new calibration."""
import os
from pathlib import Path
from hashlib import sha256
import numpy as np
import pandas as pd
from .stellar_design_v216 import B, D, O, OUT, BASE, digest, read_summary, save_json
from .stellar_variance_v216 import _scale, _covers
from .stellar_graph_v214 import local, clean
from .stellar_readout_v216 import primary, mechanism

def keys(f, early):
    return f.group.str.rsplit(':', n=1).str[0] if early else f.night

def split(train, test, early, folds=10):
    # Define membership by one endpoint but embargo *all* visits on that side.
    a, b = [f[f.kind.eq('APO/r') == early] for f in (train, test)]
    ta, te = keys(a, early), keys(b, early)
    rep = te.groupby(b.sid).agg('first' if early else 'last')
    indices = rep.map({k: int(sha256(('216:'+str(k)).encode()).hexdigest()[:12],16)%folds
                       for k in rep.unique()})
    for i in range(folds):
        selected = rep.index[indices == i]
        if not len(selected):
            continue
        held = set(te[b.sid.isin(selected)])
        reject = a.sid[ta.isin(held)].unique()
        keep = set(a.sid) - set(reject)
        assert not held.intersection(ta[a.sid.isin(keep)])
        yield selected, keep, len(held)

def cross(train, test, f, g, early):
    out = []
    for ids, keep, groups in split(f, g, early):
        z = np.stack(train.loc[train.sid.isin(keep), 'Jnoise']) if keep else np.empty((0,10))
        z = z[np.isfinite(z).all(axis=1)]
        result = _scale(z)
        q = test[test.sid.isin(ids)]
        block = dict(held_groups=groups, repeat=result, test=len(q))
        if len(z) >= 200:
            for m in 'JL':
                e = q[[m+'e',m+'n']].to_numpy()
                c = np.stack(q[m+'cov']).reshape(-1,2,2)
                floor = np.stack(q[m+'components']).reshape(len(c),-1,3)[:,2][:,[0,1,1,2]].reshape(-1,2,2)
                alt = c+floor*((result['estimate_mas']/50.)**2-1.)
                block[m] = dict(original=_covers(e,c)[1].mean(0), repeat=_covers(e,alt)[1].mean(0))
        out.append(block)
    assert sum(row['test'] for row in out)==len(test)
    return out

def endpoint(df,g,net):
    # A minus G physical sky position, median per side per target, not a second fit.
    df = df[df.triplet].set_index('sid')
    g = g[g.sid.isin(df.index)]
    z = net.reindex(g.group)
    y = local(g,z[['Gx','Gy']].to_numpy()-z[['Ax','Ay']].to_numpy())
    assert np.isfinite(y).all()
    f = pd.DataFrame(y,index=g.sid)
    mask = g.kind.eq('APO/r').to_numpy()
    early,late = [f[i].groupby(level=0).median().loc[df.index].to_numpy() for i in (mask,~mask)]
    pm = df[['Ae','An']].to_numpy()-df[['Ge','Gn']].to_numpy()
    out = {}
    for k,ix in df.groupby('sample').indices.items():
        out[k] = dict(n=len(ix), early_mas=np.median(early[ix],0),late_mas=np.median(late[ix],0),
                      relative_mas=np.median(late[ix]-early[ix],0),pm=np.median(pm[ix],0))
    return out

def position(df,g):
    # Rank projected longitudinal position within observed validation visits, by group.
    # Signed major axis is arbitrary. Fold opposite ends into the same distance bin.
    out = {}
    for name,h in [('first',g[g.kind=='APO/r']),('last',g[g.kind!='APO/r'])]:
        ids = h.drop_duplicates('sid',keep=name).index
        col = pd.Series(index=h.index,dtype=float)
        for _,a in h.groupby('group'):
            if len(a)<25:continue
            r = np.deg2rad(a.ra_deg.to_numpy())
            x = np.angle(np.exp(1j*r)/np.exp(1j*r).mean())
            z = np.c_[np.rad2deg(x)*np.cos(np.deg2rad(a.dec_deg.median())),a.dec_deg]
            z-=z.mean(0)
            d,v=np.linalg.eigh(z.T@z)
            if d[-1]/len(z)<.01:continue
            col.loc[a.index] = np.abs(2*(pd.Series(z@v[:,-1]).rank().to_numpy()-.5)/len(z)-1)
        t = h.loc[ids,['sid']].assign(rank_abs=col.loc[ids]).merge(df,on='sid',validate='1:1')
        out[name] = {str(j):mechanism(z) for j,z in t.dropna(subset=['rank_abs']).groupby(np.floor(4*t.rank_abs)) if len(z)>=10}
    return out

def run():
    assert os.environ['SLURM_JOB_ID'] and digest(B/'v2.12/release.json') == BASE
    result = dict(code=digest(Path(__file__)))
    for stage in ['dev','new']:
        path = D/('private_'+stage+'_fit.parquet')
        src = (O/'expanded' if stage=='dev' else OUT)/'private_join.parquet'
        tab = D/('private_'+stage+'_net.parquet')
        record = read_summary(D/(stage+'_net.json'))
        result[stage] = digest(path)
        assert result[stage]==read_summary(D/(stage+'_fit.json'))['sha']
        assert digest(src)==record['source'] and digest(tab)==record['sha']
        df = pd.read_parquet(path)
        t = primary(df[df['sample']!='cluster'])
        cols = 'sid group kind night observation_time a0 a1 a2 a3 ra_deg dec_deg'.split()
        g = pd.read_parquet(src,columns=cols,filters=[('sample','in',['QSO','test','held','HLC','GPS1+'])])
        g = g.sort_values(['sid','observation_time']).reset_index(drop=True)
        sub = g[g.sid.isin(t.sid)]
        result[stage+'_AG'] = endpoint(t,sub,pd.read_parquet(tab))
        if stage=='dev':
            result['position'] = position(t,sub)
            train = df[df['sample']=='test'][['sid','Jnoise']].copy()
            f = g[g.sid.isin(train.sid)][['sid','group','night','kind']].copy()
        else:
            test = t[(t['sample']=='test') & (t['mode']=='joint_multi_epoch')]
            for k in ('run','night'):
                result[k] = cross(train,test,f,g[g.sid.isin(test.sid)],k=='run')
        del g,sub,t,df
    save_json(D/'transfer.json',clean(result))

if __name__=='__main__':
    run()
