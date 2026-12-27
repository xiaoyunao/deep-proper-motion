"""Metadata positive control, spectroscopy aliases and redshift-conditioned replay."""
from .stellar_pair_v222 import *
from concurrent.futures import ThreadPoolExecutor

def run():
    spec=pd.read_parquet(B/'v2.9/adopted/v2.8/adoption/science/private_spectra.parquet',columns=['external','q','valid'])
    spec=spec[spec.valid].dropna().drop_duplicates('external',keep=False)
    alias=spec.drop_duplicates('q',keep=False).set_index('external').q
    z=pd.read_parquet(B/'v2.6/private_spectra/incremental_matched.parquet',columns=['q','Z']).drop_duplicates('q').set_index('q').Z
    info={}
    links=[]
    for stage,root in [('A',prev.D),('B',base.D)]:
        x=pd.read_parquet(root/'private_lock.parquet',columns=['physical_id','role','split','gid','origin','detection_id'])
        links.append(x)
        t=x[x.role.eq('QSO')].drop_duplicates('physical_id')
        info[stage]=[len(t),int(t.physical_id.isin(alias.index).sum())]
    x=pd.concat(links,ignore_index=True)
    assert x.detection_id.is_unique and x.groupby('physical_id').role.nunique().max()==1
    u=x[x.gid.notna()&x.gid.ne('')]
    info['gaia_shared']=int(u.groupby('gid').physical_id.nunique().gt(1).sum())
    names=read_summary(D/'private_screen.json')
    names=[n for n,v in names.items() if v=='possible']
    ids=set(alias.index)
    def check(n):
        p=B/'v2.7/main-production/origins'/(n+'.parquet')
        a=pd.read_parquet(p,columns=['status','mode','physical_id','r'])
        m=a.status.eq('finite')
        s=m&a['mode'].str.startswith('joint')
        t=a.physical_id.isin(ids)
        faint=a.r.ge(21)&a.r.lt(23)
        return np.array([len(a),m.sum(),s.sum(),(s&faint).sum(),t.sum(),(s&t).sum(),(s&t&faint).sum()])
    with ThreadPoolExecutor(6) as ex:
        for k,s in [('possible',names),('prior',x[x.role.eq('QSO')&x.split.eq('eval')].origin.unique()[:4])]:
            info[k]=np.sum(list(ex.map(check,s)),0)
    info['z']={}
    for st in ['dev','eval','inside','outside']:
        y=pd.read_parquet(base.D/f'private_J_{st}.parquet')
        y=y[y.role.eq('QSO')].copy()
        y['z']=y.physical_id.map(alias).map(z)
        info['z'][st]=dict(n=len(y),available=y.z.notna().sum(),bands={})
        for low in np.arange(0,4,.5):
            t=y[y.z.ge(low)&y.z.lt(low+.5)]
            if len(t)>=10:info['z'][st]['bands'][low]=dict(n=len(t),median=t[['pmra','pmdec']].median().values)
    save_json(D/'identity.json',clean(info))
if __name__=='__main__':run()
