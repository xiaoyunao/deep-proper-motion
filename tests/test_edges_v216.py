import numpy as np
import pandas as pd
from deep_pm import stellar_edges_v216 as b


def test_center_gauge_and_spherical_shift():
    links=np.array([0,0,1,1])
    nsc=np.array([False,True,False,False])
    x=np.arange(8,dtype=float).reshape(4,2)
    gauge=np.array([[30.,1.],[-2.,8.]])[links]
    base=np.zeros_like(x)
    assert np.allclose(b.centered(x+gauge,links,nsc,base),b.centered(x,links,nsc,base))
    f=pd.DataFrame({'ra_deg':[359.99],'dec_deg':[70.]})
    assert np.isclose(b.angular(f,(359.99,70.),.12)[0],.12)
    assert np.allclose(b.objective(np.array([0.,1.,2.])),[0,1,2])


def test_real_solve_with_synthetic_members(monkeypatch):
    n=60
    sid=np.repeat(np.arange(n),4)
    i=np.tile(np.arange(4),n)
    names=pd.Index(['SDSS:1:2','NSC:2','NSC:3','NSC:4'])
    m=((0.,0.),names,np.zeros((4,2)),np.zeros((4,48,2)))
    mod=dict(terms=[],coefficient=[],reference_shift=np.zeros((48,0)))
    monkeypatch.setattr(b.prod,'CTX',(None,[m],mod,None,[m]),raising=False)
    f=pd.DataFrame(dict(sid=sid,gi0=i,group=names[i],component=0,origin='scope',
        kind=np.where(i,'DECam/i','APO/r'),sample='ref',prole='galaxy',
        a0=1.,a1=0.,a2=0.,a3=1.,ra_deg=np.where(sid%2==0,359.95,.17),dec_deg=0.,
        sigma_east_mas=7.,sigma_north_mas=8.,observation_time=52000.+i*800,
        cx=np.sin(sid+i)+i,cy=np.cos(sid-i)-i,dxe=0.,dxn=0.,jx0=0.,jy0=0.))
    f['jkind']=f.kind
    t=f.assign(jx=f.cx,jy=f.cy,je=0.,jn=0.,sample='QSO')
    chosen=[dict(n='scope',k=0,center=(0.,0.))]
    for tag,v in [('REF',f),('STAR',t),('CHOSEN',chosen),('FULL',pd.DataFrame({'Lx':0.,'Ly':0.},index=names))]:
        monkeypatch.setattr(b,tag,v,raising=False)
    graphs={(0,tag):b.shifted((0,tag)) for tag in b.ARMS}
    monkeypatch.setattr(b,'GRAPHS',graphs,raising=False)
    out,common=b.results(0)
    assert len(common)==n
    assert len(out['arms']['core']['history'])==16
    assert max(out['arms']['core']['perturbed_target_pm']['difference']['p'])<1.e-7
    assert out['pairwise']['core15_buffer15']['p'][1]<1.e-8


def test_choice_uses_no_motion(tmp_path):
    parts=[]
    for i in range(5):
        sid=np.repeat(np.arange(i*900,i*900+800),3)
        f=pd.DataFrame(dict(sid=sid,origin='scope'+str(i),component=0,ra_deg=30.+10*i,
                            dec_deg=0.,group=np.arange(len(sid))%3,sample='ref'))
        f.loc[sid%900>=720,'sample']='QSO'
        parts.append(f)
    path=tmp_path/'metadata.parquet'
    pd.concat(parts,ignore_index=True).to_parquet(path,index=False)
    selected,allowed,count=b.choose(path)
    assert count==5 and len(selected)==len(allowed)==4


def test_boundary_contrasts():
    rows=[dict(edge=t,A=np.zeros(2),B=[t*.5,t],coreweak=i%2==0)
          for i,t in enumerate(np.linspace(.002,.449,220))]
    c=b.contrast(rows,'A','B')
    assert c['strong']['n']==110
    assert c['weak']['n']==110
    assert np.allclose(c['slope_per_deg'],[.5,1.])
    assert c['rim_offset'][0]<0
