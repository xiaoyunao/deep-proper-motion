"""v2.30 §4.4. Transfer the five held-fold, population-specific S matrices to signed means.
Use the v2.29 signed evidence only; do not train any covariance or recenter any residual.
"""
import json, os, sys, time, resource, hashlib
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
import pyarrow as pa
import healpy as hp
import fields as old
from fields_cv import fold, unpack, pack, raw
from deep_pm.catalogue_v227 import transport, group
from signed_stats import evaluate

PREV=Path(os.environ['b'])/'v2.29'
CASE=Path(os.environ['v'])/'fields'
PUB=CASE.parent/'public/fields'
INPUT=Path(os.environ['k'])/'old'
old.HERE=PREV/'fields'
HEAD='da1519f080340b0168bf461ea493b9e39edebf58'
PINS={'06_field_errors.csv':'437ed463e22a23579cb002cb908eb73ac03f45573ee6ded7b52dc8143116003a',
      '06_training.csv':'16d66803826f9df8b8a7a3a40791457de5409340a5a96cc6fe2ea07dd7af54eb',
      '04_clusters_gates.csv':'79627917ec5ebdb5fb0f3a5156c61afb7710021cb6c16739315914d1c1263ed6',
      '04_clusters_motion.csv':'ba6c09065b063188ab539fb88b46910222b03bef88b3e0ed04aa192e560482c4',
      '04_clusters_profile.json':'fd46b5ae3d186dbcd42b247ecff1813bc6a5f463e16e36f7e8c5246c1b22417f'}
def eq(a,b):np.testing.assert_allclose(a,b,atol=1.e-9,rtol=1.e-8)
def read(name):return pd.read_csv(INPUT/name,float_precision='round_trip')
def register():
    for name,pin in PINS.items():assert old.sha(INPUT/name)==pin
    u=read('04_clusters_gates.csv')
    g=u[(u.layer=='native')&(u.passed==1)]
    h=read('04_clusters_motion.csv')
    t=h[(h.layer=='native')&(h.variant=='net')]
    v=g.merge(t[['cluster','networks','effective','first_run_peak']],on='cluster',validate='1:1')
    assert len(v)==13 and v.networks.eq(1).all()
    eq(v.Z**2,v.effective)
    radii={r['name']:r['radius'] for r in json.loads((INPUT/'04_clusters_profile.json').read_text())['profiles']}
    v['R']=v.cluster.map(radii)
    v['rho']=v.alpha*v.n_off/v.n_on
    assert (v.rho.between(0.,1.,inclusive='neither')).all() and v.R.notna().all()
    temp=v[['cluster','rho','R','n_on','n_off','alpha','effective','first_run_peak','networks']].sort_values('cluster')
    prev=read('06_field_errors.csv')
    tr=read('06_training.csv')
    tr=tr[tr.method.eq('primary')].set_index(['pop','fold'])
    for (pop,k),m in prev[prev['pop'].isin(['Gaia','galaxy','Q_test'])].groupby(['pop','fold']):
        a=tr.loc[(pop,k)]
        assert a.status=='eligible' and len(m)==a.held
        assert m.block.map(fold).eq(k).all()
        for j in ['SEE','SEN','SNN']:eq(m[j],a[j])
    a=prev[prev['pop']=='Gaia']
    assert len(a)==221 and a.n.sum()==42534 and a.block.nunique()==142
    eq(a[['base_inside68','base_inside95','plus_inside68','plus_inside95']].sum(),[57,118,156,206])
    return temp,prev

def inputs(checking):
    cat=old.Catalogue(old.ROOT/'v2.27/release.json')
    assert cat.signature==old.PIN
    a,m=old.gaia()
    assert a.gid.is_unique and not (a.spec|a.reference_used|a.competition|a.holdout_reference).any()
    yield 'Gaia',a, None if checking else old.get_visits(a,m)
    del a
    if checking:
        path=old.HERE/'panel.parquet'
        stamp=json.loads(path.with_suffix('.json').read_text())
        assert stamp['release']==old.PIN and old.sha(path)==stamp['sha256']
        f=pd.read_parquet(path,use_threads=False)
    else:f=old.stationary(cat)
    g=f[f.strict]
    assert len(g)==244087 and g.held.all()
    assert g.role.eq('galaxy').all() and not g[['spec','old','competition','reference_used','trained','reserve']].any().any()
    assert f.fresh_point.sum()==19300 and not (f.strict&f.fresh_point).any()
    yield 'galaxy',g,None
    yield 'Q_test',f[f.fresh_point],None

def design(pop,a,temp,base):
    """No motion, predicted covariance or residual field enters selection."""
    tab=a[['ra','dec','ra_deg','dec_deg','origin','component','run','runs']]
    z=old.xyz(tab.ra,tab.dec);j=old.xyz(tab.ra_deg,tab.dec_deg)
    grp=tab.groupby(['origin','component'],sort=False,observed=True).ngroup().to_numpy()
    brk=np.r_[0,np.flatnonzero(np.diff(grp))+1,len(tab)]
    run=pd.factorize(tab.run.astype(str))[0]
    out=[];plan=[];tried=[];serial=0
    for lo,hi in zip(brk[:-1],brk[1:]):
        if hi-lo<10:continue
        center=z[lo:hi].mean(axis=0)
        center/=np.linalg.norm(center)
        rad=np.rad2deg(2*np.arcsin(.5*np.linalg.norm(z[lo:hi]-center,axis=1)))
        c=old.direction(center[None]);c=(float(c[0][0]),float(c[1][0]))
        co=old.direction(j[lo:hi].mean(0,keepdims=True))
        tile=int(hp.ang2pix(8,*co,lonlat=True)[0])
        r=base.loc[serial]
        assert tile==r.block and hi-lo==r.n and r.fold==fold(tile)
        keys=dict(pop=pop,field=serial,block=tile,fold=fold(tile),parent_n=hi-lo)
        serial+=1
        candidates=[]
        for s in temp.itertuples(index=False):
            on=np.flatnonzero((rad>=.1*s.R)&(rad<s.R))+lo
            off=np.flatnonzero((rad>=1.6*s.R)&(rad<np.sqrt(3.55)*s.R))+lo
            n,b=len(on),len(off)
            eligible=n>=10 and b>=10
            row=dict(pop=pop,cluster=s.cluster,attempted=1,short_on=int(n<10),short_off=int(b<10),
                     supported=int(eligible),chosen=0,comparable=0)
            tried.append(row)
            if not eligible:continue
            ix=np.r_[on,off]
            assert len(np.unique(ix))==len(ix)
            w=np.r_[np.full(n,1./n),np.full(b,-s.rho/b)]/(1-s.rho)
            neff=1/np.dot(w,w)
            peak=np.abs(np.bincount(run[ix],weights=w)).max()
            ratio=neff/s.effective;dp=abs(peak-s.first_run_peak)
            dist=abs(np.log(ratio))+2*dp
            flag=.5<=ratio<=2 and dp<=.25
            info=dict(**keys,cluster=s.cluster,n_on=n,n_off=b,R=s.R,rho=s.rho,
                      equivalent_alpha=s.rho*n/b,neff=neff,ratio=ratio,peak=peak,
                      peak_gap=dp,distance=dist,comparable=int(flag),l1=np.abs(w).sum(),
                      maximum=np.abs(w).max(),weight_sum=w.sum(),arm_on=w[:n].sum(),arm_off=w[n:].sum(),
                      singleFrac=np.mean(tab.runs.values[ix]==1),parentRadius=rad.max(),
                      onRadius=np.median(rad[on-lo]),offRadius=np.median(rad[off-lo]),networks=1)
            candidates.append((dist,s.cluster,ix,w,info,row))
        if candidates:
            _,_,ix,w,info,row=min(candidates,key=lambda t:t[:2])
            info['choices']=len(candidates)
            row.update(chosen=1,comparable=info['comparable'])
            plan.append((ix,w,c,info))
        out.append(dict(**keys,available=int(bool(candidates)),choices=len(candidates)))
    assert serial==len(base)
    support=pd.DataFrame(tried).groupby(['pop','cluster'],sort=True).sum().reset_index()
    records=[]
    for ix,w,c,s in plan:
        for i,wt in zip(ix,w):
            records.append(dict(field=s['field'],cluster=s['cluster'],physical_id=a.physical_id.iat[i],w=wt))
    if records:
        log=pd.DataFrame(records)
        assert log.physical_id.is_unique
        path=CASE/(pop+'_membership.parquet')
        if path.exists():
            pd.testing.assert_frame_equal(log,pd.read_parquet(path),check_exact=True)
        else:log.to_parquet(path,index=False)
        print('membership frozen',pop,len(plan),len(log),old.sha(path),flush=True)
    return plan,support,out

def output(pop,a,support,plan,base):
    """Aggregate the two mutually exclusive arms and then form their signed mean."""
    x,V,rep,ext=old.basis_values(a,'DR3' if pop=='Gaia' else 'zero')
    visits={} if support is None else {k:t.reindex(a.physical_id).to_numpy() for k,t in support.items()}
    run=a.run.astype(str).values
    results=[]
    for ix,w,center,info in plan:
        z=old.rotate(a.ra.values[ix],a.dec.values[ix],(np.full(len(ix),center[0]),np.full(len(ix),center[1])))
        ut=np.einsum('nij,nj->ni',z,x[ix])
        draws=rep[ix]@z.transpose(0,2,1)
        I=z@V[ix]@z.transpose(0,2,1)-draws.transpose(0,2,1)@draws/47
        X=z@ext[ix]@z.transpose(0,2,1)
        n=info['n_on']
        arms=[slice(0,n),slice(n,None)]
        for key,bins in zip(['on','off'],arms):
            info[key+'E'],info[key+'N']=ut[bins].mean(0)
            info[key+'MeanR']=float(np.nanmean(a.r.values[ix[bins]])) if np.isfinite(a.r.values[ix[bins]]).any() else np.nan
        for k in ['first','early','late','night']:
            if k=='first':
                u,b=[set(run[ix[sl]]) for sl in arms]
            elif k in visits:
                u,b=[set().union(*visits[k][ix[sl]]) for sl in arms]
            else:continue
            info.update({k+'_on':len(u),k+'_off':len(b),k+'_common':len(u&b),k+'_jaccard':len(u&b)/len(u|b)})
        info['E'],info['N']=w@ut
        A=np.einsum('i,ijk->jk',w*w,I)
        B=np.einsum('i,ijk->jk',w*w,X)
        d=np.einsum('i,ijk->jk',w,draws)
        C=d.T@d/47.
        d0,d1=[draws[s].mean(0) for s in arms]
        for tag,M in [('I',A),('X',B),('R',C),('Ron',d0.T@d0/47.),('Roff',d1.T@d1/47.)]:
            info.update(pack(M,tag))
        cross=d0.T@d1/47.
        for ax,vv in zip(('EE','EN','NE','NN'),cross.flat):info['cross'+ax]=vv
        F=A+B+C
        info.update(pack(F,'V'))
        S=unpack(base.loc[[info['field']]],'S')[0]
        info.update(pack(S,'S'))
        info['independentFactor']=info['arm_on']**2+info['arm_off']**2
        info['maximumFactor']=info['l1']**2
        results.append(info)
    if not results:return pd.DataFrame()
    t=pd.DataFrame(results)
    u=t[['E','N']].to_numpy(float)
    for k,m in [('base_',0),('plus_',1),('arms_',t.independentFactor.values[:,None,None]),
                ('upper_',t.maximumFactor.values[:,None,None])]:
        for col,values in raw(u,unpack(t,'V')+unpack(t,'S')*m).items():
            t[k+col]=values
    t['delta']=t.plus_nll-t.base_nll
    return t

def verify_private(pop,a,signed):
    """Independent geometry, weight and covariance implementation using original source rows."""
    a=a.set_index('physical_id',drop=False)
    members=pd.read_parquet(CASE/(pop+'_membership.parquet'))
    assert members.physical_id.is_unique and members.field.nunique()==len(signed)
    g=a.groupby(['origin','component'],observed=True)
    for field,q in members.groupby('field'):
        h=signed.loc[field]
        f=a.loc[q.physical_id].reset_index(drop=True)
        assert f.origin.nunique()==1 and f.component.nunique()==1 and q.cluster.eq(h.cluster).all()
        allrows=g.get_group((f.origin.iat[0],f.component.iat[0]))
        # Dot product angle check is independent of chord screening in the first pass.
        p=old.xyz(allrows.ra,allrows.dec)
        center=p.mean(0);center/=np.linalg.norm(center)
        theta=np.rad2deg(np.arccos(np.clip(p@center,-1,1)))/h.R
        pos=(theta>=.1)&(theta<1)
        neg=(theta>=1.6)&(theta<np.sqrt(3.55))
        assert set(allrows.physical_id[pos])==set(f.physical_id[q.w.values>0])
        assert set(allrows.physical_id[neg])==set(f.physical_id[q.w.values<0])
        w=np.where(q.w.values>0,1.,-h.equivalent_alpha)/(pos.sum()-h.equivalent_alpha*neg.sum())
        eq(w,q.w.values)
        c=tuple(k[0] for k in old.direction(center[None]))
        r=transport(f.ra,f.dec,c)
        if pop=='Gaia':
            b=group(f,w,c)
            comp=r@np.stack(f.Tg).reshape(-1,2,2)@r.transpose(0,2,1)
            X=np.einsum('i,ijk->jk',w*w,comp)
            motion=b['motion']-w@np.einsum('nij,nj->ni',r,f[['TgE','TgN']].values)
            I,R=b['independent'],b['shared']
        else:
            d=np.stack(f.rep).reshape(-1,48,2)@r.transpose(0,2,1)
            R=np.cov(np.average(d,axis=0,weights=w).T)
            V=f[['ve','en','en','vn']].to_numpy(float).reshape(-1,2,2)
            C=r@V@r.transpose(0,2,1)
            I=np.einsum('i,ijk->jk',w*w,C-d.transpose(0,2,1)@(d-d.mean(1,keepdims=True))/47)
            X=np.zeros((2,2))
            motion=w@np.einsum('nij,nj->ni',r,f[['E','N']].values)
        eq(motion,[h.E,h.N])
        for k,x in [('X',X),('I',I),('R',R),('V',I+X+R)]:
            eq(x,unpack(signed.loc[[field]],k)[0])
    print('independent source recheck',pop,len(signed),len(members),flush=True)
    return len(signed),len(members)

def main(checking):
    assert __debug__ and os.environ.get('SLURM_JOB_ID')
    os.umask(0o077)
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    CASE.mkdir(exist_ok=True);PUB.mkdir(exist_ok=True,parents=True)
    templates,base=register()
    print('historical anchors verified',flush=True)
    if checking:
        records=pd.read_csv(PUB/'signed.csv.gz',float_precision='round_trip')
        verified={}
        for pop,tab,_ in inputs(True):
            v=records[records['pop']==pop].set_index('field')
            if not len(v):continue
            verified[pop]=dict(zip(['fields','members'],verify_private(pop,tab,v)))
        (PUB/'verified.json').write_text(json.dumps(dict(inputs=PINS,base=HEAD,private_readback=verified),indent=2))
        return
    templates.to_csv(PUB/'templates.csv',index=False)
    data=[];sup=[];frames=[]
    for pop,tab,prior in inputs(False):
        tab=old.sorted_fields(tab)
        oldtab=base[base['pop']==pop].set_index('field')
        plan,support,out=design(pop,tab,templates,oldtab)
        sup.append(support);frames+=out
        if not plan:continue
        data.append(output(pop,tab,prior,plan,oldtab))
        old.log('signed',pop,len(data[-1]))
    u=pd.concat(data,ignore_index=True)
    assert not u.duplicated(['pop','field']).any()
    pd.DataFrame(frames).to_csv(PUB/'availability.csv',index=False)
    pd.concat(sup,ignore_index=True).to_csv(PUB/'support.csv',index=False)
    u.to_csv(PUB/'signed.csv.gz',index=False,compression=dict(method='gzip',mtime=0))
    evaluate(u,PUB)
if __name__=='__main__':
    main(sys.argv[1:]==['verify'])
