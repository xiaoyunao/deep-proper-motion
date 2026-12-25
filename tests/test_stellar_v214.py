import numpy as np
import pandas as pd
from deep_pm.stellar_graph_v214 import Effects,connected,solve
from deep_pm.stellar_frames_v213 import GP
from deep_pm.stellar_replay_v214 import influence
from deep_pm.stellar_model_v213 import basis
from deep_pm.stellar_terms_v214 import masked
from deep_pm.stellar_bench_v214 import kernel

def test_shared_gaia_and_gauge():
    i=np.tile(np.arange(4),16)
    sid=np.repeat(np.arange(16),4)
    f=pd.DataFrame(dict(sid=sid,group=i,cx=12+i,cy=i*.5,dxe=12.,dxn=0.,
        sample='anchor',kind='a',prole='point',a0=1.,a1=0.,a2=0.,a3=1.,
        sigma_east_mas=7.,sigma_north_mas=8.))
    f[GP]=np.zeros((len(f),10))
    f['G0']=2.
    f['G6']=1.
    a,r,_=solve(f,list(range(4)),i,'A',{},extra=Effects({},False),prior=True)
    np.testing.assert_allclose(a,np.outer(np.arange(4),[1,.5]),atol=1e-8)
    np.testing.assert_allclose(r[:, :, 0],np.tile(r[0,:,0],(4,1)),atol=1e-8)
    assert .2<r[0,:,0].std()<.9
    assert connected(f,pd.Index(range(4))).nunique()==1
    f.loc[f.group>=2,'sid']+=20
    assert connected(f,pd.Index(range(4))).nunique()==2

def test_translation_and_projection():
    t=np.array([2002.,2005.,2015.,2018.])
    y=np.c_[t-2000,2*t-4000]
    w=np.repeat(np.eye(2)[None]*25,4,axis=0)
    R,pm=influence(t,y,w,(40.,35.))
    np.testing.assert_allclose(R.sum(1),0.,atol=1e-8)
    d=np.array([[0.,-11.],[0.,-11.],[0.,0.],[0.,0.]])
    np.testing.assert_allclose(np.einsum('kij,ij->k',R,d),influence(t,y+d,w,(40.,35.))[1]-pm,atol=1e-7)

def test_pivot_and_range():
    g=pd.DataFrame(dict(Bg=[20.,22.,23.],Br=[19.,21.,21.],mag=[np.nan,25.,19.],ze=.7,zn=.4))
    for form in ['linear','hinge','saturate','spline']:
        s=dict(population='point',pivot=.7,mp=19.,form=form,knots=[.2,.9,1.2],
               colour='gr',domain=[-1,1.5],m_domain=[18,22])
        c=np.array([.4,.95,1.3])
        u=dict(s,pivot=1.03)
        np.testing.assert_allclose(basis(c,s),basis(c,u)+basis(np.array([1.03]),s),atol=1e-12)
        n=basis(c,s).shape[1]
        s.update(use=[True]*(n+4),coef=[1.]*(n+4))
        assert np.isfinite(masked(g,s,'D')).all()
        assert np.all(masked(g,s,'D')[-1]==0)

def test_batched_identity():
    x=np.eye(4).reshape(1,2,2,4)
    b,v=kernel(np,x,np.ones((1,2,2,1)),np.tile(np.eye(2),(1,2,1,1)))
    np.testing.assert_allclose(b,1)
    np.testing.assert_allclose(v[0],np.eye(4))

def test_support_is_per_source_and_includes_every_member():
    from deep_pm.stellar_final_v214 import matched,intervals
    g=pd.DataFrame({'sid':[1,1,2,2,3,3],'group':['a','b','a','c','a','x']})
    table=pd.DataFrame({'conn':[1,1,2]},index=['a','b','c'])
    assert matched(g,table,'conn').tolist()==[True,True,False,False,False,False]
    v=np.full((36,2,2),1.5)
    v[:,1]*=2
    out=intervals(v,np.ones_like(v)*2,np.arange(len(v))//4,0)
    np.testing.assert_allclose(out['paired'][0,1,:3],[1.5,1.5,1])
    np.testing.assert_allclose(out['paired'][1,0],0)

def test_pivot_with_class_intercept_preserves_motion():
    from deep_pm.stellar_compare_v213 import refit
    t=np.array([2001.,2004.,2014.,2018.,2020.])
    z=np.c_[np.sin(t),np.cos(t)]
    c=np.linspace(.55,.9,len(t))
    base=np.c_[20*(t-2015.5),-30*(t-2015.5)]
    spec=dict(form='spline',pivot=.803,knots=[.36,.79,.98])
    b=np.array([-42.6,8.5])
    gamma=-19.34
    alt=dict(spec,pivot=.596)
    newgamma=gamma+(basis(np.array([alt['pivot']]),spec)@b)[0]
    def trajectory(a,g):
        y=base-z*(basis(c,a)@b+g)[:,None]
        return y,refit(t,y,np.tile(np.eye(2)*2500.,(len(t),1,1)),(40.,35.),None,None)[0]
    before=trajectory(spec,gamma)
    after=trajectory(alt,newgamma)
    for x,y in zip(before,after):np.testing.assert_allclose(x,y,atol=1e-9)
    assert np.linalg.norm(before[1]-trajectory(alt,gamma)[1])>.01

def test_schur_without_exposure_pairs():
    from deep_pm.stellar_cg_v214 import factor
    import scipy.sparse as sp
    rng=np.random.default_rng(214)
    a=rng.normal(size=(14,9))
    n=sp.eye(14,format='csr')*45
    h=sp.csr_matrix(a)
    free=np.arange(2,14)
    b=rng.normal(size=(14,8))
    result=factor(n,[(None,None,None,None,None,h,h,None)],free,None)(b)
    np.testing.assert_allclose(result[free],np.linalg.solve((n.toarray()-a@a.T)[2:,2:],b[free]),atol=1e-9)
    assert (result[:2]==0).all()

def test_union_retains_group_with_only_one_reference_class():
    i=np.tile(np.arange(4),16)
    sid=np.repeat(np.arange(16),4)
    f=pd.DataFrame(dict(sid=sid,group=i,cx=12+i,cy=i*.5,dxe=12.,dxn=0.,
        sample=np.where(sid<8,'ref','anchor'),kind='a',prole='point',
        a0=1.,a1=0.,a2=0.,a3=1.,sigma_east_mas=7.,sigma_north_mas=8.))
    f[GP]=np.zeros((len(f),10))
    f['G0']=2.
    f['G6']=1.
    f=f[(sid<8)|(i<3)].reset_index(drop=True)
    a,r,_=solve(f,list(range(4)),f.group.to_numpy(),'H',{},extra=Effects({},False),prior=True)
    np.testing.assert_allclose(a,np.outer(np.arange(4),[1,.5]),atol=1e-8)
    np.testing.assert_allclose(r[:, :, 0],np.tile(r[0,:,0],(4,1)),atol=1e-8)

def test_summary_same_member_and_signed_frame_contrast(monkeypatch):
    from deep_pm import stellar_final_v214 as final
    i=np.arange(60)
    f=pd.DataFrame(dict(sid=i,origin=i//10,early=i//3,late=i//4,
             sample='QSO',strict=True,wide=True,drift=i==5,mode='joint_multi_epoch',zone=3,
             r=21.3,plotmag=21.3,colour=.7,chrom=False,nocolour=False,bands='APO/r,DECam/g',
             xiao_pm_e=2.,xiao_pm_n=1.,nsc_pm_e=3.,nsc_pm_n=-1.,newnight=True,newgroup=True,
             span=13.,Dfrac=.5,Lfrac=.2,Mfrac=0.,outside=False,newcore=True,cross=False,
             direct=True,obs_gi=np.nan,skyra=21.,skydec=-4.))
    cols={}
    for j,m in enumerate('CJDLGAHXYZTNRU'):
        for name in ('e','n','se','sn','commone','commonn'):
            cols[m+name]=np.full(len(i),1.+j/10 if name=='n' else 1.)
    for key in ['jsee','jsen','auxe','auxn']:cols[key]=np.ones(len(i))
    monkeypatch.setattr(final,'TABLE',pd.concat([f,pd.DataFrame(cols)],axis=1),raising=False)
    _,q=final.summary(('QSO','strict'))
    assert q['strict21']['J']['n']==60 and q['nsc']['n']==0 and q['noSD']['n']==60
    np.testing.assert_allclose(q['frame_ci'][:,0],[[0,.1],[0,.1]],atol=1.e-8)
    assert q['21']['ci_early']['groups']==20
    assert 'two_xiao_21' not in q['official']
    assert q['trends']['joint'][0][-1].shape==(2,13,2)
    assert final.block_interval(np.ones((4,4)),np.arange(4)) is None
    _,w=final.summary(('QSO','wide'))
    assert w['all']['n']==60 and w['without_drift']['21']['n']==59
