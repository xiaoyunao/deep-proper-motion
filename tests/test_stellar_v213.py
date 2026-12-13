import numpy as np
import pandas as pd
from deep_pm.stellar_frames_v213 import GP,solve,eligible,phot_noise,factors
from deep_pm.stellar_compare_v213 import refit
from deep_pm.stellar_model_v213 import basis

def test_frames_known_offset_correlated_prior():
    i=np.tile(np.arange(4),14)
    s=np.repeat(np.arange(14),4)
    g=pd.DataFrame(dict(sid=s,group=i,cx=i+10.,cy=i*.5,dxe=10.,dxn=0.,
        kind='a',prole='point',sample=np.where(s<7,'ref','anchor'),
        a0=1.,a1=0.,a2=0.,a3=1.,sigma_east_mas=5.,sigma_north_mas=6.))
    g[GP]=np.ones((56,10))
    assert eligible(g[g['sample']=='ref'],g[g['sample']=='anchor'])[2].sid.nunique()==7
    for v in 'AGH':
        m=g[(v=='H')|(g['sample']==('ref' if v=='G' else 'anchor'))]
        a,d,_=solve(m,list(range(4)),i[m.index],v,{})
        np.testing.assert_allclose(a-a[0],np.outer(np.arange(4),[1,.5]),atol=1e-8)
        assert d.shape==(4,24,2)

def test_missing_colour_magnitude_only_and_shared_errors():
    g=pd.DataFrame(dict(Bg=[20,np.nan,32],Br=[19,19,19],ze=1.,zn=0.,mag=19.))
    spec=dict(colour='gr',population='point',form='linear',knots=[0,.5,1.2],
        pivot=.4,mp=18,domain=[-1,2],m_domain=[17,21],coef=[5,0,0,2,0],use=[True]*5)
    x,dc,dm=factors(g,spec)
    np.testing.assert_allclose((x@spec['coef'])[:,0],[5,2,2])
    np.testing.assert_allclose((dc+dm)[:,0],[7,2,2])
    z=phot_noise([6,6,9],'DECamg')
    assert np.array_equal(z[0],z[1]) and not np.array_equal(z[1],z[2])

def test_nonlinear_pivot():
    for name in ('linear','saturate','hinge','spline'):
        np.testing.assert_allclose(basis(np.asarray([.8]),dict(form=name,knots=[-.1,.4,1.1],pivot=.8)),0,atol=1.e-8)

def test_ground_fit_has_no_target_prior():
    t=np.array([2002.,2004.,2017.,2019.])
    x=(t-2015.5)[:,None]*[2,-3]
    c=np.tile(np.eye(2)*2500,(4,1,1))
    p=refit(t,x,c,(0.,0.),None,None)
    q=refit(t,x,c,(0.,0.),2*x,None,np.ones((4,2,5)))
    np.testing.assert_allclose(p[0],q[0])
    np.testing.assert_allclose(q[1],[-2,3],atol=1.e-7)
