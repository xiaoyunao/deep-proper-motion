"""Exploratory controls on signed residuals. Never used for fitting or model choice."""
from .stellar_readout_v215 import O,BASE,B,os,pd,np,digest,read_summary,save_json,clean,Path,arrays
from .stellar_model_v213 import demean

def check(p):
    # Same sensors, identical fixed effects and no clipping for either population.
    b=p[p.groupby('sid').group.transform('nunique')>=2].copy()
    if not len(b):return dict(n=0)
    x=b[['ze','zn']].to_numpy()*(b.iz.to_numpy()-.3)[:,None]
    y=b[['Je','Jn','Ie','In']].to_numpy()
    sid=pd.factorize(b.sid)[0]
    y-=pd.DataFrame(y).groupby(sid).transform('mean').to_numpy()
    design=np.c_[x,y]
    for _ in range(4):
        design=demean(design,[sid,pd.factorize(b.group)[0]],np.ones(len(b)))
    t=design[:,:2]
    r=design[:,2:].reshape(-1,2,2)
    q=np.c_[(t*t).sum(1),np.einsum('nmi,ni->nm',r,t)]
    def solve(z):return z[...,1:]/z[...,0:1]
    result=dict(n=len(b),sources=b.sid.nunique(),information=q[:,0].sum(),
           slope=solve(q.sum(0)),slope_clip=np.einsum('nmi,ni->m',r.clip(-180,180),t)/q[:,0].sum())
    for k in ['origin','night']:
        v=pd.DataFrame(q).groupby(b[k].to_numpy()).sum().to_numpy()
        n=len(v)
        w=v[:,0]/v[:,0].sum()
        top=w.argmax()
        d=dict(n=n,neff=1/(w@w),maximum=w.max(),omit=solve(v.sum(0)-v[top]))
        if n>=5:
            rng=np.random.default_rng(215)
            boot=solve(v[rng.integers(n,size=(1200,n))].sum(1))
            d.update(ci=np.percentile(boot,[2.5,97.5],axis=0),gain=np.percentile(abs(boot[:,1])-abs(boot[:,0]),[2.5,97.5]))
        result[k]=d
    return result

def spatial(g):
    modes='JILRG'
    y,_=arrays(g,modes)
    c=pd.DataFrame(y.reshape(len(y),-1)).groupby(g.origin.to_numpy())
    x=c.median()[c.size()>=15].to_numpy().reshape(-1,len(modes),2)
    if len(x)<5:return dict(n=len(x))
    r=(x*x).sum(2)
    b=np.random.default_rng(215).integers(len(r),size=(1200,len(r)))
    a=np.sqrt(r[b].mean(1))
    return dict(n=len(r),modes=modes,rms=np.sqrt(r.mean(0)),ci_vs_J=np.percentile(a-a[:,[0]],[2.5,97.5],axis=0),
        better_vs_J=(r<r[:,[0]]).sum(0))

def centered_qso(p):
    from .stellar_factorial_v215 import i_model,ker,local,V
    src=O/'expanded/private_join.parquet'
    assert digest(src)==read_summary(O/'intake.json')['sha']
    q=p[p['sample']=='QSO']
    fields='sid group origin kind night sample Bi Bz mag ze zn pointlike a0 a1 a2 a3 jx jy'.split()
    g=pd.read_parquet(src,columns=fields,filters=[('sample','==','QSO'),('kind','==','DECam/i')])
    g=g[g.sid.isin(q.sid)].copy()
    g['prole']=np.where(g.pointlike,'point','galaxy')
    model=i_model(read_summary(V/'terms.json')['terms'])
    shift,ok,_=ker.component(g,model,False)
    g=g[ok[:,0]].copy()
    assert g.groupby(['sid','group']).size().equals(q.groupby(['sid','group']).size())
    g['iz']=g.Bi-g.Bz
    g['newnight']=g.night.isin(q.loc[q.newnight,'night'])
    y=g[['jx','jy']].to_numpy()-g.groupby('sid')[['jx','jy']].transform('mean').to_numpy()
    g[['Je','Jn']]=local(g,y)
    g[['Ie','In']]=local(g,y-shift[ok[:,0],0])
    return pd.concat([p[p['sample']=='test'],g],ignore_index=True)

def run():
    assert os.getenv('SLURM_JOB_ID') and digest(B/'v2.12/release.json')==BASE
    sig=read_summary(O/'factorial.json')
    assert all(digest(O/('private_'+k+'.parquet'))==s for k,s in sig['tables'].items())
    p=pd.read_parquet(O/'private_position.parquet')
    p=centered_qso(p[p.strict])
    common=set(p.group[p['sample']=='test'])&set(p.group[p['sample']=='QSO'])
    out={}
    for k,z in p.groupby('sample'):
        out[k]=check(z)
        out[k+'_overlap']=check(z[z.group.isin(common)])
    t=pd.read_parquet(O/'private_motion.parquet')
    t=t[t.strict&t.joint&(t.zone.eq(3)&t['mode'].astype('string').str.startswith('joint',na=False)|
            t['sample'].eq('held')&t.span.ge(1))]
    field={}
    for k,z in t.groupby('sample'):
        field[k]=spatial(z)
        for i in [21,22]:
            h=z[z.r.between(i,i+1,inclusive='left')]
            if len(h):field[k+str(i)]=spatial(h)
    save_json(O/'centered.json',clean(dict(fit=digest(O/'factorial.json'),code=digest(Path(__file__)),common=len(common),response=out,field=field)))
if __name__=='__main__':run()
