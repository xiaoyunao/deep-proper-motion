import numpy as np
import pandas as pd
from deep_pm import stellar_errors_v219 as e
from deep_pm.stellar_fresh_v219 import opportunities
from deep_pm.stellar_seal_v219 import select
from deep_pm.stellar_final_v219 import delete_influence


def test_noise():
    # shared data covariance subtracts two cross terms
    w=np.array([np.diag([4.,9.])])
    d=np.array([[1.,2.]])
    np.testing.assert_allclose(e.residual_cov(w,d,.5),[np.diag([3.,7.])])
    c=np.array([[[4.,1.8],[1.8,1.]]]*2)
    y=np.array([[2.,1.],[2.,-1.]])
    z,h=e.hits(y,c)
    assert h[:,0:2].all() and h[0,-1] and not h[1,-1]


def test_tracks():
    f=pd.DataFrame(dict(sid=[1,1,1,2,2],origin='x',component=0,sample='QSO',r=22.5,refmag=22.,
        group=['SDSS:2:1','NSC:a','NSC:b','SDSS:1:2','NSC:c'],kind=['APO/r','a','b','APO/r','c'],
        night=['0','1','2','0','4'],observation_time=[52000,53500,54000,51500,54500],
        newrun=True,newnight=[True,False,True,True,True],newgroup=True))
    a,r=opportunities(f)
    assert a.indep.tolist()==[False,True]
    assert r['QSO']['22.5-23']['novel']=={'early':1,'both':1}


def test_prioritize():
    def row(i):
        return dict(name=str(i),roles=['ordinary','fresh'],runs=[i],new_runs=int(i>0),
                    new_nights=1,new_exp=1,external_faint=1,ground_faint=2,Je=1e5*i)
    rows=[row(i) for i in range(32)]
    sel=select(rows)
    assert len(sel)==28 and '0' not in sel
    assert sel==select(rows[::-1])


def test_ellipses_and_paired():
    u=np.arange(30)
    g=pd.DataFrame(dict(Je=1.+u,Jn=0.,Te=2.+2*u,Tn=0.,Jcov=[np.eye(2).ravel()]*30,
                        origin=u%6,early=u%8,late=u%5))
    out=e.measure(g)
    assert out['rates'][0]==1/30 and out['rates'][1]==1.
    assert out['groups']['origin']['eff']==6
    z=delete_influence(g)
    assert np.isclose(z['early']['max'][4],0)


def test_guard():
    import runpy
    from pathlib import Path
    check=runpy.run_path(str(Path(__file__).parents[1]/'scripts/v219-submit.py'))['within']
    assert check(.8,0,0,.05,pilot=True)
    assert not check(.8,0,0,.051,pilot=True)
    assert not check(.8,.60,.07,.02)
    assert check(.8,.60,.07,.02,True)
    assert not check(.7,.61,.07,.03,True)
    assert not check(.8,np.nan,0,.01)


def test_matched_support_retains_origin_and_scan():
    u=np.arange(30)
    g=pd.DataFrame(dict(Je=u,Jn=u/2.,early=u%3,late=u%5,origin=u%2,sid=u,stage='x'))
    h=g.iloc[:17].copy()
    z=e.common(g,h,['origin','early'])
    assert z['paired'][0]['n']==17 and z['paired'][1]['blocks']==2
    assert e.common(g,g.iloc[:2],['origin'])['paired'][0]=={'n':2}
