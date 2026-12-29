"""Unify requested corners; retain original library predictions separately for replay."""
from .intake_v226 import *
from . import predict_v225 as old
ROOT=D/'study'
NODE=D/'knots'
FIELDS=['ra_deg','dec_deg','component','gi0','group']
HIST=D/'history'
def parts():
    return [ROOT/str(i) for i in range(4)]+([D/'extra'/str(i) for i in range(4,8)] if (D/'extra/7/read.json').exists() else [])
def historical():
    HIST.mkdir(exist_ok=True)
    note=HIST/'lock.json'
    if note.exists():
        verified(HIST/'panel.parquet',read_summary(note)['panel'])
        return
    f=old.data()
    f=f[f.use.isin(['validate','cluster','gaia','GPS1+','HLC','held','ordinary'])].reset_index(drop=True)
    assert f.detection_id.is_unique and f[f.use.eq('gaia')].sid.nunique()==1612
    assert len(f[f.use.eq('gaia')])==42591
    p=old.D/'pred.parquet'
    verified(p,read_summary(old.D/'public/predict.json')['sha'])
    q=pd.read_parquet(p,columns=['sid','detection_id','support','te','tn'])
    g=f.merge(q,on=['sid','detection_id'],validate='one_to_one')
    assert len(g)==len(f)
    trace('historical',g.groupby('use').support.agg(['size','sum']))
    save_json(note,dict(panel=pack(g,HIST/'panel.parquet'),n=len(g)))
def main():
    check()
    assert len(parts())==8, "registered supplement incomplete"
    NODE.mkdir(exist_ok=True)
    historical()
    if not getattr(prod,'CTX',None):prod.setup(B)
    h=pd.read_parquet(HIST/'panel.parquet',columns=FIELDS+['kind','split','support','detection_id','physical_id'])
    fresh=[];sign={}
    for d in parts():
        a=read_summary(d/'read.json')
        v=pd.read_parquet(verified(d/'visits.parquet',a['panel']),columns=FIELDS+['detection_id','physical_id'])
        sign[d.name]=a
        fresh.append(v)
    v=pd.concat(fresh,ignore_index=True)
    assert v.detection_id.is_unique and not v.physical_id.isin(h.physical_id).any() and not v.detection_id.isin(h.detection_id).any()
    # Newly recompute all missing fallback corners and an overlap in both eras.
    overlap=h[h.support].groupby(['split','component',h.kind.eq('APO/r')]).head(8)
    need=pd.concat([h[~h.support],overlap])
    requests=pd.concat([v[FIELDS],need[FIELDS]],ignore_index=True)
    del fresh,v
    info=fields(NODE,requests)
    tests={}
    for (k,outside),a in overlap.groupby(['component',overlap.split.eq('outside')]):
        old.grid.D=B/('v2.19' if outside else 'v2.17')
        old.grid.LOOKUP.clear()
        old.grid.prepare_lookup(k)
        q0,q1,ok=old.lookup(a,k)
        assert ok.all()
        r,s=lookup(NODE,k,a)
        diff=abs(r-np.concatenate([q0[:,None],q1],axis=1))
        trace('overlap',k,outside,diff.max())
        assert diff.max()<1e-4
        tests[k,outside]=dict(n=len(a),early=int(a.kind.eq('APO/r').sum()),offset=diff[:,0].max(),noise=diff[:,1:].max())
    lock=clean(dict(parts=sign,history=read_summary(HIST/'lock.json'),knots=info,overlap=tests,
            missing_before=int((~h.support).sum()),sources=[digest(Path(p.__file__)) for p in (prod,fit,grid)]))
    save_json(D/'T_positions.json',lock)
    seal('positions',lock)
if __name__=='__main__':main()
