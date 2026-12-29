"""Final paired table columns, from sealed ground fits only. No candidate fitting."""
from .supplement_v225 import *
from scipy.stats import t

def measures(q,k):
    p=pm(q,k)
    ve,vn,en=q[[k+'ve',k+'vn',k+'en']].to_numpy().T
    det=ve*vn-en*en
    assert np.all(det>0)
    d=(vn*p[:,0]**2+ve*p[:,1]**2-2*en*p[:,0]*p[:,1])/det
    hit=np.linalg.norm(p,axis=1)>20
    was=np.linalg.norm(pm(q,'A'),axis=1)>20
    bycell=q.groupby('cell')[[k+'E',k+'N']].median()
    return dict(n=len(q),sky=med(bycell.to_numpy()),
        fixed=np.average(p,axis=0,weights=1/(q.Ave+q.Avn)),
        center68=np.quantile(np.linalg.norm(p-med(p),axis=1),.68),
        ellipse=[(d<-2*np.log1p(-a)).mean() for a in [.68,.95]],
        tail_in=(hit&~was).sum(),tail_out=(~hit&was).sum(),
        p68=np.quantile(np.linalg.norm(p,axis=1),.68),median=med(p))

def effect(q):
    def stats(k):
        p=pm(q,k)
        r=np.linalg.norm(p,axis=1)
        s=slope(q[['r','obs_gi']].assign(pm_e=p[:,0],pm_n=p[:,1]))
        return np.r_[np.quantile(r,.68),(r>20).mean(),abs(s[0]) if s is not None else [np.nan]*2,abs(med(p))]
    a=stats('A')
    z=stats('D')-a
    z[0]/=a[0]
    return z

def block(task):
    label,q,b=task
    out={}
    for col,g in b.items():
        parts=[]
        ids=pd.factorize(g.key)[0]%32
        for _,h in g.groupby(ids):
            a=q[~q.sid.isin(h.sid)]
            if len(a)>=10:parts.append(effect(a))
        n=len(parts)
        if n>=5:
            s=np.std(parts,axis=0)*np.sqrt(n-1)
            out[col]=[n,s*t.ppf(.975,n-1),s*t.ppf(1-.05/8,n-1)]
    return label,dict(n=len(q),point=effect(q),blocks=out,
       half=np.max([u[1] for u in out.values()],0) if out else None,
       joint=np.max([u[2] for u in out.values()],0) if out else None)

def main():
    assert os.getenv('SLURM_JOB_ID')
    f,v,s=collect()
    del s
    masks=v[v.sd].groupby('sid').agg(nscan=('group','nunique'),minref=('neff','min'))
    f=f.join(masks,on='sid')
    f['seen_i']=f.sid.isin(v.sid[v.kind.eq('DECam/i')])
    f['cell8']=hp.ang2pix(8,f.ra_deg,f.dec_deg,lonlat=True)
    f['cell16']=hp.ang2pix(16,f.ra_deg,f.dec_deg,lonlat=True)
    s=pd.read_parquet(D/'extra.parquet',columns=['sid','stage']).drop_duplicates()
    f['source']=f.sid.map(s.set_index('sid').stage)
    out={'input':digest(D/'fits.json'),'strata':{},'rms':{}}
    tasks=[]
    for name,q in f[f.use.isin(['validate','gaia','HLC','GPS1+','held'])].groupby('use'):
        for label,a in ([('all',q)] if name=='gaia' else [(str(i),q[q.r.between(i,i+1,inclusive='left')]) for i in [21,22]]):
            if len(a)<10:continue
            z=name+'/'+label
            masks={'all':a,'single':a[a.nscan==1],'multi':a[a.nscan>1],'lowref':a[a.minref<5],
              'i':a[a.seen_i],'no_i':a[~a.seen_i],'point':a[a.pointlike.fillna(False).astype(bool)],'hq':a[a.passes==127],
              'M':a[a.applied],'noM':a[~a.applied],'local':a[a.local],'neither':a[~(a.local|a.applied)]}
            masks.update({label0:chunk for label0,chunk in a.groupby('source')})
            out['strata'][z]={u:({k:measures(x,k) for k in FOUR} if len(x)>=10 else {'n':len(x)}) for u,x in masks.items()}
            for c in ('cell','cell16'):
                h=a.groupby(c)
                cnt=h.size()
                good=cnt>=10
                out['rms'][z+'/'+c]=dict(n=cnt[good].sum(),cells=good.sum(),
                    values={k:np.sqrt(np.square(h[[k+'E',k+'N']].median().loc[good].values).sum(1).mean()) for k in FOUR+['wrong']} if good.any() else {})
            for sub,q0 in ([('',a),('hq',masks['hq'])] if name=='validate' else [('',a)]):
                if len(q0)<10:continue
                g=v[v.sid.isin(q0.sid)]
                b={c:q0[['sid',c]].rename(columns={c:'key'}) for c in ['cell','cell8']}
                for col,h,idx in [('scan',g[g.sd],'group'),('exp',g[~g.sd],'group'),('night',g[~g.sd],'night')]:
                    b[col]=h[['sid',idx]].rename(columns={idx:'key'}).drop_duplicates()
                tasks.append((z+sub,q0[['sid','r','obs_gi','AE','AN','DE','DN']],b))
    with ProcessPoolExecutor(min(8,len(tasks)),mp_context=get_context('fork')) as pool:
        out['effects']=dict(pool.map(block,tasks))
    for z,e in out['effects'].items():
        if 'hq' in z:continue
        v=out['strata'][z]['all']
        np.testing.assert_allclose(e['point'][0],v['D']['p68']/v['A']['p68']-1,atol=1.e-10)
    save_json(D/'public/readout.json',clean(out))
    print('Readout verified',len(tasks),flush=True)
if __name__=='__main__':main()
