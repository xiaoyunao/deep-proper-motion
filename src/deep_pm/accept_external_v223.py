"""Read signed control identities, select final J by physical_id and measure transfer.

No PM fitting, recalibration, rematching or new train/test split. Residuals have
sign J minus external, except held positions (observed minus predicted).
"""
import os
from pathlib import Path
from time import monotonic
import numpy as np
import pandas as pd
from .accept_quality_v223 import (EDGES,MAG,MODES,numbers,errors,diag,jack,
                                  groupkeys,scatter,fraction,bounds,clean)
from .io import digest,read_summary,save_json

MASTER='83bcffaa47fc3a3d709cdef079d667d6f3b52e6932fe8413bec2f8b23810758b'
PROOF={'eval':'f1f05fc80ab2baefd2f468b9a339138fa16384d9e11fc1bea4912453114b5af9',
       'inside':'5b2cd4ae6c0d6911070dc07f51c048e0c3cd08165cdb43c7624482474f8ac3e4',
       'outside':'8f79e16b46a2c2c3cbae78a8a0c49c82253e813739d564e0a76824eb37a2be7d'}

def check(path,sha):
    assert digest(path)==sha,path
    return path

def bin_index(x):
    return np.searchsorted(EDGES,np.asarray(x,float),side='right')-1

def support(g):
    """Predefined layers. Density is density of the validation panel itself."""
    freq=g.groupby('sky32').r.transform('size')
    return dict(quality=g.high_quality,one=g.sdss_runs.eq(1),
                visits=pd.cut(g.nfit,[0,4,10,25,100,np.inf]),
                density=pd.cut(freq,[0,10,30,100,300,1000,np.inf]))

def strata(g):
    return {name:{str(k):diag(f) for k,f in g.groupby(labels,observed=True) if len(f)>=10}
            for name,labels in support(g).items()}

def errdiag(g,ci=False):
    """No external cross-axis covariance supplied. Vary inter-catalog correlations."""
    x=g[['pm_e','pm_n']].to_numpy(float)
    h=numbers(x)
    if len(g)<10:return h
    if ci:h['axis_ci']=jack(x,None,groupkeys(g))
    a=g[['error_e','error_n']].to_numpy(float)
    s=g[['ve0','vn0']].to_numpy(float)**.5
    ok=np.isfinite(a).all(axis=1)&(a>0).all(axis=1)
    h['E0']=errors(x,*[g[k].to_numpy(float) for k in ['ve','cen','vn']])
    if ok.sum()>=10:
        x,a,s=x[ok],a[ok],s[ok]
        h.update(error_external=np.median(a,0),error_J=np.median(s,0),sensitivity=[])
        for rho in [0,.25,.5]:
            z=x/np.sqrt(s*s+a*a-2*rho*s*a)
            h['sensitivity'].append(dict(rho=rho,axis1=[fraction(abs(u)<=1) for u in z.T],
                                         axis2=[fraction(abs(u)<=2) for u in z.T],nmad=scatter(z)))
    return h

def by_origin(f):
    return {str(k):errdiag(g) for k,g in f.groupby('source_flag',observed=True,dropna=False)}

def tracks(g):
    out={}
    for k in ['e','n']:
        y=g['pm_'+k].to_numpy(float)
        x=g['J_'+k].to_numpy(float)
        ref=g['other_'+k].to_numpy(float)
        rg=np.arange(-40.,41.)
        bins=[]
        for l in np.arange(-40,40,4):
            sel=(x>=l)&(x<l+4)
            if sel.sum()>=30:bins.append([l+2,sel.sum(),np.median(y[sel]),scatter(y[sel]),np.median(ref[sel]),scatter(ref[sel])])
        out[k]=dict(N=len(x),pm=np.histogram2d(x,ref,(rg,rg))[0].astype(int),hist=np.histogram2d(x,y,(rg,rg))[0].astype(int),bins=bins,edges=rg)
    return out

def transfer(f,states,hist):
    assert f.loc[f.matched,'ground_id'].is_unique
    f=f.rename(columns={'mode':'prior_mode','r':'ext_r'})
    s=states.reindex(f.loc[f.matched,'ground_id'])
    valid=np.isfinite(s.pm_e+s.pm_n)
    missing=int(s['mode'].isna().sum())
    changed=(s['mode'].to_numpy()!=f.loc[f.matched,'prior_mode'].to_numpy())&valid.to_numpy()
    print('matched historical, missing, no PM, changed mode',len(s),missing,int((~valid).sum())-missing,int(changed.sum()),flush=True)
    assert not np.any(changed)
    f=f.join(states,on='ground_id',how='left',validate='many_to_one')
    f['a']=bin_index(f.ext_r)
    f['b']=bin_index(f.r)
    truth=np.isfinite(f.other_e+f.other_n)
    diff=np.hypot(f.pm_e-f.other_e,f.pm_n-f.other_n)
    f['vector']=truth&f.matched&(diff<=np.maximum(10,.15*np.hypot(f.other_e,f.other_n)))
    f['finite']=f.matched&np.isfinite(f.pm_e+f.pm_n)
    f['joint']=f.finite&f.scan_zone.eq(3)&f['mode'].isin(MODES)
    f['selected']=f.matched&f.high_quality.eq(True)
    f['multi']=f.joint&f['mode'].eq(MODES[0])
    f['J_e']=f.pm_e;f['J_n']=f.pm_n
    f['ve0']=f.ve;f['vn0']=f.vn
    f.pm_e-=f.other_e
    f.pm_n-=f.other_n
    ok=(f.error_e>0)&(f.error_n>0)&np.isfinite(f.error_e+f.error_n)
    f.ve+=f.error_e.where(ok)**2
    f.vn+=f.error_n.where(ok)**2
    m=f.loc[f.finite&truth]
    out=dict(missing_index=missing,position_only=int((~valid).sum())-missing,n=len(f),matched=int(f.matched.sum()),missing_reference=int((~truth).sum()),
             unknown_r=int(m.r.isna().sum()),unknown_external_r=int(f.ext_r.isna().sum()),
             overlap={},hist=tracks(m[m.multi & m.b.between(2,3)]))
    for i,lo in enumerate(MAG):
        a=f[f.a==i]
        project=m[(m.b==i)&m.joint]
        ext=m[(m.a==i)&m.joint]
        multi=project.loc[project.multi]
        same=project.loc[project.a==i]
        old=next((z for z in hist if str(z['mag'])==lo),None)
        d=dict(n=len(a),project=errdiag(project,True),external=errdiag(ext),both=errdiag(same,True),
               multi=errdiag(multi,True),two=errdiag(project.loc[~project.multi]),
               hq=errdiag(project.loc[project.selected],True),lost=errdiag(project.loc[~project.selected]),
               flags=by_origin(project),all_modes={str(k):errdiag(h) for k,h in m[m.b==i].groupby('mode',observed=True)})
        if len(a):
            d['opportunity']={k:fraction(a[k].fillna(False)) for k in ['matched','finite','shifted','vector','joint','multi','selected']}
            d['opportunity']['joint_vector']=fraction(a.joint&a.vector)
            d['opportunity']['selected_vector']=fraction(a.selected&a.vector)
            d['opportunity']['by_flag']={str(k):dict(n=len(t),matched=fraction(t.matched),vector=fraction(t.vector))
                                         for k,t in a.groupby('source_flag',observed=True,dropna=False)}
        if old:
            d['historical_delta']=[len(a)-old['all_parent']['parent'],int(a.joint.sum())-old['main_n']]
            print(lo,'external, joint differences',d['historical_delta'],flush=True)
        if i>=2 and len(project)>=10:d['by']=strata(project)
        out['overlap'][lo]=d
    out['fine']=[]
    for lo in np.arange(20.,23.5,.25):
        h=f[f.ext_r.between(lo,lo+.25,inclusive='left')]
        d=h[h.joint&np.isfinite(h.pm_e+h.pm_n)]
        if len(h)>=30 and len(d)>=30:
            v=d[['pm_e','pm_n']].to_numpy(float)
            out['fine'].append(dict(r=lo+.125,n=len(d),median=np.median(v,0),nmad=scatter(v),
                    joint=fraction(h.joint),matched=fraction(h.matched),selected=fraction(h.selected)))
    return out

def read_panel(b,stage):
    """Read J only. Index digest covers each signed chunk and its record order."""
    root=b/'v2.22'
    if stage in ('eval','inside'):root=root/'stable'
    idx=read_summary(check(root/f'private_index_{stage}.json',PROOF[stage]))
    target=b/'v2.21'/f'private_J_{stage}.parquet'
    anchor=read_summary(target.with_name(f'J_{stage}.json'))
    table=pd.read_parquet(check(target,anchor['sha'])).set_index('sid',verify_integrity=True)
    chunks=[];arrays=[]
    for item in idx:
        d=root/item['folder']
        path=lambda n:check(d/n,item['hash'][n])
        src=pd.read_parquet(path('src'))
        pm=pd.read_parquet(path('pm'),filters=[('label','=','J')]).set_index('sid',verify_integrity=True)
        src=src.join(pm[['de','dn','e','n','ve','ven','vn']],on='sid',how='left',validate='one_to_one')
        assert len(src)==item['n'] and np.isfinite(src.e+src.n).all()
        chunks.append(src)
        with np.load(path('full.npz'),allow_pickle=False) as ar:
            arrays.append({k:ar['J'+k] for k in ['response','cov','pred','halves','state']})
    f=pd.concat(chunks,ignore_index=True)
    assert f.sid.is_unique and f.physical_id.is_unique and len(f)==len(table)
    t=table.loc[f.sid]
    assert np.array_equal(t.physical_id,f.physical_id) and np.array_equal(t.role,f.role)
    v={k:np.concatenate([u[k] for u in arrays]) for k in arrays[0]}
    assert v['response'].shape[1:]==(48,4)
    np.testing.assert_allclose(v['cov'].sum(1),np.stack(t.cov4).reshape(-1,4,4),rtol=1e-7,atol=1e-5)
    np.testing.assert_allclose(v['state'][:,2:],t[['pmra','pmdec']].values,rtol=1e-8,atol=1e-5)
    return f,v,anchor['sha']


def aperture(g,x):
    """Restore the 0.21 degree field test with its actual 48 signed responses."""
    from .stellar_groups_v219 import _geometry,ngc
    out={}
    for role,m,n in [('QSO',21,10),('QSO',22,5),('held',None,10)]:
        a=g.loc[g.role.eq(role)]
        if m:a=a[a.r.between(m,m+1,inclusive='left')]
        sets=[]
        for _,f in a.groupby('origin',sort=True,observed=True):
            center=np.median(ngc.unit(f.ra,f.dec),axis=0)
            xy,R=_geometry(f,center/np.linalg.norm(center))
            sel=np.random.default_rng(219).permutation(len(f))
            sel=sel[np.linalg.norm(xy[sel],axis=1)<np.rad2deg(2*np.sin(np.deg2rad(.21)/2))][:n]
            if len(sel)!=n:continue
            u=f.index.to_numpy()[sel]
            rot=R[sel]
            v=np.einsum('nab,nb->na',rot,x['state'][u,2:])
            noise=np.einsum('nab,ndb->nda',rot,x['response'][u][:,:,[1,3]])
            parts=x['cov'][u][:,:,[1,3]][:,:,:,[1,3]]
            np.testing.assert_allclose(parts[:,2],np.array([np.cov(m0.T) for m0 in x['response'][u][:,:,[1,3]]]),rtol=1e-8,atol=1e-6)
            ind=np.einsum('nab,nbc,ndc->ad',rot,parts[:,[0,1,3]].sum(1),rot)/n**2
            cov=np.cov(noise.mean(0).T)
            l=n//2
            v1,v2=v[:l].mean(0),v[l:].mean(0)
            allvar=(ind+cov).trace()
            sets.append([*v.mean(0),v1@v2,np.linalg.norm(v1-v2)**2*l*(n-l)/n**2,
                         ind.trace(),cov.trace(),allvar,np.linalg.norm(v.mean(0))**2])
        entry=dict(n=len(a),fields=len(sets),size=n,origins=a.origin.nunique())
        if sets:
            stats=lambda d:np.r_[d[:3],np.sqrt(np.maximum(0,d[3:]))]
            S=np.array(sets)
            entry['point']=stats(S.mean(0))
            if len(S)>=5:
                entry['origin_ci']=bounds(entry['point'],[stats((S.sum(0)-v)/(len(S)-1)) for v in S])
        out[role+str(m or '')]=entry
    return out

def repeat(f,x):
    out={'n':len(f)}
    if not len(f):return out
    single=f.runs.eq(1).to_numpy()
    out['one_scan']=fraction(single)
    for name,p in [('night',x['pred'][:,:6]),('run',x['pred'][:,6:]),('split',x['halves'])]:
        y=p[f.index]
        a=np.isfinite(y).all(1)
        r=dict(available=fraction(a),n=len(f),one_dropped=int((~a&single).sum()))
        if not np.any(a):
            out[name]=r
            continue
        z=y[a]
        if name=='run':assert not np.any(a&single)
        r.update(values=numbers(z[:,:2]),E0=errors(z[:,:2],z[:,2],z[:,3],z[:,5]),
                 hist=np.histogram(np.linalg.norm(z[:,:2],axis=1),np.geomspace(.1,10000,81))[0])
        out[name]=r
    return out

def panel_metrics(p,x,states):
    q=states.reindex(p.physical_id).reset_index(drop=True)
    valid=np.isfinite(q.pm_e+q.pm_n).to_numpy()
    skipped=p[~valid].role.value_counts().to_dict()
    print('archived support',int(valid.sum()),len(q),'not joined',skipped,flush=True)
    if not valid.all():
        x={k:v[valid] for k,v in x.items()}
        p=p.loc[valid].reset_index(drop=True)
        q=q.loc[valid].reset_index(drop=True)
    pm_err=abs(x['state'][:,2:]-q[['pm_e','pm_n']].to_numpy())
    cov_err=abs(x['cov'].sum(1)[:,[1,1,3],[1,3,3]]-q[['ve','cen','vn']].to_numpy())
    out=dict(not_joined=skipped,n=len(p),max_pm=pm_err.max(),max_cov=cov_err.max(),
             discrepancy=int(((pm_err.max(1)>1.e-5)|(cov_err.max(1)>1.e-5)).sum()))
    if out['discrepancy']:
        # A positional checkpoint with members different from J is not a transferable error test.
        out['status']='J cache mismatch; no transfer'
        return out
    out['circles']=aperture(p,x)
    out['held_position']={}
    for pop in ('ordinary','test'):
        subset=p[p.role.eq(pop)]
        a=dict(all=repeat(subset,x))
        for i,lo in enumerate(MAG):
            a[lo]=repeat(subset[bin_index(q.loc[subset.index,'r'])==i],x)
        out['held_position'][pop]=a
    test=p.role.eq('test')
    a=p.loc[test]
    if len(a)>0:
        z=q.loc[test].copy()
        z[['pm_e','pm_n','ve','cen','vn']]=a[['e','n','ve','ven','vn']].to_numpy()
        direct=a[['de','dn']].to_numpy()
        five=a[['e','n']].to_numpy()
        speed=np.linalg.norm(x['state'][test,2:]-direct,axis=1)
        da=np.hypot(*(five-direct).T)
        axiserr=(a[['ve','vn']].values-q.loc[test,['ve','vn']].values)
        out['gaia']=dict(projected=diag(z,True),direct=numbers(direct),projection_effect=numbers(five-direct),
                         ref_speed=np.percentile(speed,[50,95,100]),ge50=int((speed>=50).sum()),
                         projection_shift=np.percentile(da,[50,95,100]),
                         external_sigma=np.median(np.sqrt(np.maximum(0,axiserr)),axis=0),by=strata(z),
                         bright_r=diag(z[z.r<21]),r_unknown=int(z.r.isna().sum()),
                         hist=np.histogram(np.linalg.norm(five,axis=1),np.geomspace(.1,10000,81))[0],
                         speed_slices={str(l):diag(z[(speed>=l)&(speed<h)]) for l,h in [(0,10),(10,50),(50,100),(100,np.inf)]})
    return out

def query(paths,ids,root):
    import duckdb,healpy as hp
    import hashlib
    raw=root/'private_external_j.parquet'
    done=root/'external_index.json'
    key=dict(index=digest(root/'receipts/index.json'),ids=hashlib.sha256(pd.util.hash_pandas_object(ids,index=False).to_numpy().tobytes()).hexdigest())
    if not done.exists():
      with duckdb.connect() as db:
        cpu=min(20,int(os.environ.get('NCPU',20)))
        db.execute(f"set threads={cpu};set memory_limit='29GB';set preserve_insertion_order=false;set max_temp_directory_size='45GB'")
        db.execute('set temp_directory=?',[os.environ['TMPDIR']])
        db.register('wanted_keys',pd.DataFrame({'physical_id':ids.to_numpy()}))
        db.read_parquet([str(z) for z in paths]).create_view('idx')
        states=db.sql("""select physical_id,status,mode,r,pm_e,pm_n,ve,cen,vn,ra_deg,dec_deg,
                     scan_zone,high_quality,nfit,sdss_runs,run,night from idx inner join wanted_keys using (physical_id)""").df()
        dest=raw.with_suffix('.part')
        states.to_parquet(dest,index=False,compression='zstd')
        dest.replace(raw)
        save_json(done,dict(key=key,sha=digest(raw)))
    rec=read_summary(done)
    assert rec['key']==key
    states=pd.read_parquet(check(raw,rec['sha'])).set_index('physical_id',verify_integrity=True)
    print('index',len(ids),len(states),states.status.value_counts().to_dict(),flush=True)
    for res in [16,32]:
        states[f'sky{res}']=hp.ang2pix(res,states.ra_deg.to_numpy(),states.dec_deg.to_numpy(),lonlat=True)
    return states

def run(b):
    start=monotonic()
    w=b/'v2.23'
    check(b/'v2.12/release.json',MASTER)
    paths=sorted((w/'index').glob('*.parquet'))
    proof=w/'receipts/index.json'
    parts=read_summary(proof)['parts']
    assert len(paths)==len(parts)==33
    for p,part in zip(paths,parts):
        assert p.stat().st_size==part['bytes'] and read_summary(p.with_suffix('.json'))==part and part['n'][3]==0
    ext=read_summary(b/'v2.11/external_inputs.json')
    hist=read_summary(b/'v2.12/stellar.json')
    sign=dict(master=MASTER,index=digest(proof),external=ext,panels=PROOF,archive=digest(b/'v2.12/stellar.json'),
              code=digest(Path(__file__)),metrics=digest(Path(__file__).with_name('accept_quality_v223.py')))
    out=w/'external.json'
    if out.exists():
        assert read_summary(out)['inputs']==sign
        return
    pairs={};controls={};ids=[];panel_inputs={}
    for tag in ('HLC','GPS1+'):
        fn=check(b/'v2.11'/('private_'+tag+'.parquet'),ext[tag])
        f=pd.read_parquet(fn,columns='ground_id matched shifted r mode other_e other_n error_e error_n source_flag'.split())
        pairs[tag]=f
        ids.append(f.loc[f.matched,'ground_id'])
        print(tag,len(f),flush=True)
    for stage in PROOF:
        p,x,sha=read_panel(b,stage)
        controls[stage]=(p,x)
        ids.append(p.physical_id)
        panel_inputs[stage]=sha
        print('controls',stage,len(p),flush=True)
    control=pd.concat([p.physical_id for p,x in controls.values()],ignore_index=True)
    assert control.is_unique
    wanted=pd.concat(ids,ignore_index=True).drop_duplicates()
    assert not wanted.isna().any()
    print('unique IDs',len(wanted),monotonic()-start,flush=True)
    states=query(paths,wanted,w)
    print('index joined',monotonic()-start,flush=True)
    result=dict(inputs=sign,panel_inputs=panel_inputs,n=len(wanted),stars={},panels={},edges=np.geomspace(.1,10000,81))
    for stage,(p,x) in controls.items():
        result['panels'][stage]=panel_metrics(p,x,states)
        print('matched archive',stage,result['panels'][stage]['max_pm'],result['panels'][stage]['max_cov'],flush=True)
    for tag,f in pairs.items():
        result['stars'][tag]=transfer(f,states,hist[tag])
        print(tag,monotonic()-start,flush=True)
    save_json(out,clean(result))

if __name__=='__main__':
    assert os.environ.get('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')

