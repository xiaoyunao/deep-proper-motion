import numpy as np
import pandas as pd
from deep_pm.stellar_network_v215 import peel,design,kernels

def test_peel_and_reweight():
    sid=np.repeat(np.arange(8),3)
    i=np.tile(np.arange(3),8)
    f=pd.DataFrame(dict(sid=sid,group=i,cx=12+i,cy=i*.5,dxe=0.,dxn=0.,
        sample='ref',kind='a',prole='galaxy',a0=1.,a1=0.,a2=0.,a3=1.,
        sigma_east_mas=7.,sigma_north_mas=8.))
    h=f.copy()
    h.loc[h.sid>=5,'group']=4
    assert set(peel(h).sid)==set(range(5))
    assert peel(h[h.sid!=0]).empty
    a,r,meta=kernels.solve(f,list(range(3)),i,'G',{},fixed_updates=6)
    assert meta['iterations']==7
    np.testing.assert_allclose(a-a[0],np.outer(np.arange(3),[1,.5]),atol=1e-8)
    assert np.max(abs(r))<1e-8

def test_reference_geometry():
    v=np.zeros(4)
    x=design(v,v,np.array([1.7,np.nan,.7,1.7]),np.array([[.8,.6,0]]*3+[[0.,1.,0.]]),(0.,0.))
    np.testing.assert_allclose(x,[[.75,0],[0,0],[0,0],[0,0]],atol=1e-9)

def test_disentangle_i():
    from deep_pm.stellar_factorial_v215 import i_model
    from pathlib import Path
    import json
    terms=json.loads(Path('results/summary/v214_terms.json').read_text())['terms']
    f=pd.DataFrame(dict(sid=[10,11,12],prole=['point','point','galaxy'],kind='DECam/i',
       Bi=[20.,20.,20.],Bz=[19.7,18.,19.7],mag=20.,vi=.01,vz=.01,
       a0=1.,a1=0.,a2=0.,a3=1.,ze=.4,zn=-.7))
    x,q,r=kernels.component(f,i_model(terms),True)
    u,_,_=kernels.component(f,terms)
    assert q.sum()==1 and q[0,0]
    np.testing.assert_allclose(x[0,0],u[0,0])
    assert not x[1:].any() and not x[:,1:].any() and np.isfinite(r).all()
    assert terms['DECam/i']['point']['use'][-1]

def test_paired_north_and_tail():
    from deep_pm.stellar_readout_v215 import compare
    y=np.ones((100,2,2))
    y[:,1,1]=-1.5
    y[0,1,0]=21
    z=compare(y,np.ones_like(y)*2,np.array([[0,1],[1,0]]))
    np.testing.assert_allclose(z[:,1],[.5,-.5])
    np.testing.assert_allclose(z[:,3],[1,-1])
    np.testing.assert_allclose(z[:,4],[-1,1])

def test_same_member_replay(monkeypatch,tmp_path):
    import json
    from pathlib import Path
    from deep_pm import stellar_factorial_v215 as a
    from deep_pm import stellar_network_v215 as n
    cfg=json.loads(Path('results/summary/v214_terms.json').read_text())
    monkeypatch.setattr(kernels,'ND',48)
    monkeypatch.setattr(a,'IM',a.i_model(cfg['terms']),raising=False)
    monkeypatch.setattr(a,'MODEL',cfg['terms'],raising=False)
    monkeypatch.setattr(a,'GAMMA',cfg['gamma'],raising=False)
    m=((0.,0.),pd.Index(['g1','g2','g3']),np.zeros((3,2)),np.zeros((3,48,2)))
    mod=dict(terms=[['DECam/g','dcr','galaxy']],coefficient=[0.],noise=np.zeros((48,1)),reference_shift=np.zeros((48,1)))
    monkeypatch.setattr(a.prod,'CTX',(None,[m],mod,None,[m]),raising=False)
    i=np.tile(np.arange(3),30)
    f=pd.DataFrame(dict(sid=np.repeat(np.arange(30),3),group=m[1][i],component=0,gi0=i,cx=12.+i,cy=i*.5,dxe=0.,dxn=0.,
        sample='ref',kind='DECam/i',prole='galaxy',a0=1.,a1=0.,a2=0.,a3=1.,mag=20.,z=.5,ze=.4,zn=.3,night=1,sec_z=1.2,
        sigma_east_mas=7.,sigma_north_mas=8.,Bi=20.,Bz=19.8,vi=.01,vz=.01,pointlike=False,ra_deg=0.,dec_deg=0.,
        p22=0.,chrom=False,magok=False,obs_gi=np.nan,r=19.,magnitude_error_median=.03,observation_time=54000+800*i,
        jx0=0.,jy0=0.,jkind='DECam/i',newnight=False,newgroup=True))
    f['physical_id']=f.sid.astype(str)
    for name,value in dict(F=f,INDEX={0:np.arange(len(i))},TMP=tmp_path,SIGN=[],CFG=cfg).items():
        monkeypatch.setattr(n,name,value,raising=False)
    n.piece((0,'LGP'))
    h=pd.read_parquet(tmp_path/'0LGP.parquet')
    f['jx']=f.cx
    f['jy']=f.cy
    f['pointlike']=True
    _,_,_,v,e=a.positions(f,0,h.reindex(f.group))
    np.testing.assert_allclose(v['I']-v['J'],v['K']-v['L'])
    np.testing.assert_allclose(v['I']-v['J'],v['G']-v['X'])
    assert np.isfinite(e['G']).all()

def test_reference_keys(tmp_path):
    from deep_pm import stellar_network_v215 as net
    import inspect,re,duckdb
    query=re.search('db.execute\\("""(.*?)"""',inspect.getsource(net.basis),re.S)[1]
    pd.DataFrame(dict(reference=['a','b','c'],rid=[1,2,3])).to_parquet(tmp_path/'index')
    pd.DataFrame(dict(rid=[1],ra=4.,dec=3.,gi=.9)).to_parquet(tmp_path/'colour')
    with duckdb.connect() as db:
        db.register('wanted',pd.DataFrame(dict(wanted_key=['a','c'])))
        z=db.execute(query,[str(tmp_path/'index'),str(tmp_path/'colour')]).df().set_index('selected_key')
    assert set(z.index)=={'a','c'} and np.isnan(z.loc['c','gi']) and z.loc['a','gi']==.9
