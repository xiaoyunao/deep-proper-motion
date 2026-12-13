"""Regenerate connected reference solutions once, with the signed v2.12 galaxy terms."""
import os,sys
from pathlib import Path
import numpy as np
import pandas as pd
from numba import set_num_threads
from .production_targets_v27 import context
from .production_reference_v27 import inputs,point,draw_range,native
from .closure_reference_v210 import exposure_table,sky_basis,forward_jacobian
from .closure_schur_v210 import shifts,response,regauge
from .zero_point import read_checkpoint
from .io import read_summary,save_json,digest

def physical(b,k,m,ptr,g):
    w=b/'v2.10'
    phot=w/'active'/str(k)/'sources.parquet'
    parent=read_summary(w/f'response_{k}.json')
    assert digest(phot)==parent['ticket']['sources'] and m[-1]==parent['ticket']['graph']
    t=pd.read_parquet(phot)
    assert t.rid.is_unique
    col=np.full(len(ptr)-1,np.nan)
    ra=np.full_like(col,float(m[0][0]))
    dec=np.full_like(col,float(m[0][1]))
    ix=t.rid.to_numpy(int)
    col[ix],ra[ix],dec[ix]=t.gi,t.ra,t.dec
    ra[~np.isfinite(col)]=m[0][0]
    dec[~np.isfinite(col)]=m[0][1]
    v=exposure_table(w).reindex(m[1])
    meta=read_summary(b/'v2.11/response.json')
    band=pd.Index(meta['kinds']).get_indexer(v.kind)
    np.testing.assert_array_equal(band,np.load(w/f'private_response_{k}.npz')['band'])
    zen=v[['zx','zy','zz']].fillna(0.).to_numpy()
    sky=np.empty((len(col),3,3))
    jac=np.empty((len(col),2,2))
    for i in range(0,len(col),500000):
        a=slice(i,i+500000)
        sky[a]=sky_basis(ra[a],dec[a])
        jac[a]=forward_jacobian(ra[a],dec[a],m[0])
    return shifts(ptr,g,sky,jac,zen,col),band,meta

def prepare(b,k,m,c):
    src=b/c['folder']
    root=b/'v2.12/production'
    target=root/'reference'/f'component-{k:04d}'
    target.mkdir(parents=True,exist_ok=True)
    bind=target/'private_numeric_binding.json'
    ticket=dict(graph=m[-1],lock=digest(b/'v2.12/lock.json'),code=digest(Path(__file__)),
          exposure=digest(b/'v2.10/active/times.parquet'),source=digest(src/'private_numeric_binding.json'))
    if bind.exists():
        assert read_summary(bind)['dependencies']==ticket
        return
    files=read_summary(src/'private_numeric_binding.json')['files']
    for key in ['ptr','groups','names','precision','values']:
        fn=key+'.npy'
        assert digest(src/fn)==files[fn]
        if key!='values':
            if not (target/fn).exists():(target/fn).symlink_to(src/fn)
            assert (target/fn).resolve()==(src/fn).resolve()
    ptr,g,y,names=[np.load(src/(key+'.npy'),mmap_mode='r') for key in ['ptr','groups','values','names']]
    np.testing.assert_array_equal(names,m[1].to_numpy())
    delta,band,meta=physical(b,k,m,ptr,g)
    model=read_summary(b/'v2.12/lock.json')['model']
    theta={q[0]:v for q,v in zip(model['terms'],model['coefficient']) if q[2]=='galaxy'}
    coef=np.array([theta.get(name,0) for name in meta['kinds']])
    np.testing.assert_array_equal(coef,meta['coefficient'])
    z=np.lib.format.open_memmap(target/'values.npy','w+',dtype=y.dtype,shape=y.shape)
    correction=np.where(band>=0,coef[band],0.)
    count=0
    for i in range(0,len(g),1000000):
        sl=slice(i,i+1000000)
        a=delta[sl]*correction[g[sl],None]
        count+=np.count_nonzero(a.any(1))
        z[sl]=y[sl]-a
        assert np.isfinite(z[sl]).all()
    z.flush()
    files={n+'.npy':digest(target/(n+'.npy')) for n in ['ptr','groups','names','values','precision']}
    save_json(bind,dict(dependencies=ticket,files=files,n=len(g),corrected=count))
    print('bound',k,len(g),count,flush=True)

def finalize(b,k,m):
    root=b/'v2.12/production'
    path,check,binding,files=inputs(root,k)
    ptr,g,prec,y,names=files
    assert (check/'robust.sha256').exists()
    saved=read_checkpoint(check/'robust.npz')
    nsc=np.array(m[1].str.startswith('NSC:'))
    z=regauge(saved['point'],0,nsc)
    draws=np.stack([read_checkpoint(check/f'draw-{i:03d}.npz')['point'] for i in range(48)],1)
    draws-=draws.mean(1,keepdims=True)
    draws-=np.median(draws[nsc],axis=0)[None]
    delta,band,meta=physical(b,k,m,ptr,g)
    model=read_summary(b/'v2.12/lock.json')['model']
    noise=np.zeros((48,len(meta['kinds'])))
    for i,(kind,term,role) in enumerate(model['terms']):
        if role=='galaxy':
            noise[:,meta['kinds'].index(kind)]=np.array(model['reference_shift'])[:,i]
    (basis,error),parity=response(ptr,g,prec,saved['weight'],delta,band,len(meta['kinds']))
    old=np.load(b/f'v2.11/private_response_{k}.npz')['shift']
    for i,d in enumerate(noise):
        draws[:,i,:]=regauge(z+draws[:,i,:],basis@d,nsc)-z
    assert np.isfinite(z).all() and np.isfinite(draws).all()
    result=path/'adopted.npz'
    np.savez(result,names=names,position=z,draws=draws)
    out=dict(component=k,sha=digest(result),parent=m[-1],inputs=binding,
             groups=len(names),nsc=int(nsc.sum()),error=error.max(),parity=parity,
             nonlinearity=np.percentile(np.linalg.norm(z-m[2]-old,axis=1),[50,95,99,100]))
    print('reference',k,out['nonlinearity'],flush=True)
    return out

def adopt(w):
    sig='7aaa4eaff34eb9331b4b2a43277ab557416c74475b707c28b7782d33f6b97cec'
    assert digest(w/'lock.json')==sig
    v=read_summary(w/'validation.json')
    assert v['lock']==sig and v['endpoint']==digest(w/'endpoint.json')
    d=read_summary(w/'endpoint.json')
    assert d['bias'] and d['protection'] and d['upper'][0]<0
    p=v['geometry']['point']
    assert p[2]<.80*p[0] and v['crossnight_p68'][1]<v['crossnight_p68'][0]
    assert digest(Path('docs/protocol_v212.md'))==read_summary(w/'lock.json')['protocol']
    save_json(w/'adoption.json',dict(adopt=True,model='J',lock=sig,validation=digest(w/'validation.json'),
       development=digest(w/'development.json'),transfer=digest(w/'transfer.json'),directions=digest(w/'directions.json'),
       limitations=['22-23 north sign reversal and broad block interval','weak z transfer at bright end',
                    'disjoint sky and time transfer underpowered','shared upstream Gaia frame']))
    print('Adopt J',sig,flush=True)

def run(b,action,*args):
    w=b/'v2.12'
    root=w/'production'
    if action=='point' and not (w/'adoption.json').exists():adopt(w)
    gate=read_summary(w/'adoption.json')
    assert gate['adopt'] and gate['lock']==digest(w/'lock.json') and gate['validation']==digest(w/'validation.json')
    if action=='draw':
        draw_range(root,0,*map(int,args))
        return
    _,models,sha,_=context(b)
    cs=read_summary(b/'v2.7/main-production/adopted_reference.json')['components']
    if action=='point':
        set_num_threads(64)
        for k in [1,2,3,0]:
            prepare(b,k,models[k],cs[k])
            if k:
                _,check,ticket,files=inputs(root,k)
                native.fit_component(*files,draws=48,seed=ticket['seed'],checkpoint=check)
            else:point(root,k,64)
    elif action=='final':
        set_num_threads(64)
        rec=[finalize(b,k,m) for k,m in enumerate(models)]
        save_json(root/'reference.json',dict(parent=sha,adoption=digest(w/'adoption.json'),components=rec))

if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion',*sys.argv[1:])
