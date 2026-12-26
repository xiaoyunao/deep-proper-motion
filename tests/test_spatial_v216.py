import numpy as np
import pandas as pd
from deep_pm.stellar_spatial_v216 import prepare,pairs,cluster,split,run,transport,rotated


def sample(n=250,kind='QSO'):
    rng=np.random.default_rng(605)
    g=pd.DataFrame(dict(sid=np.arange(n),ra=(rng.normal(0,.32,n)%360),dec=rng.normal(71.,.2,n),
        sample=kind,mode='joint_multi_epoch',origin=np.arange(n)%8,early=np.arange(n)%6,
        late=np.arange(n)%11,r=rng.uniform(21.,23.,n)))
    for m in 'en':
        g['J'+m]=rng.normal(.8,1,n)
        g['L'+m]=g['J'+m]/2
        g['G'+m]=g['L'+m]*.8
        g['H'+m]=g['G'+m]*2
    return g

def test_transport_ra_wrap_and_pole():
    a,b=np.deg2rad([359.,1.])
    for d in (0.,75.,89.998):
        x=np.deg2rad([d])
        e,n,h,k=transport(np.array([a]),x,np.array([b]),x)
        u,v=rotated(np.array([[[1.,0.],[0.,1.]]]),e,n)
        np.testing.assert_allclose(u*u+v*v,1.,atol=1e-10)
        np.testing.assert_allclose(h*h+k*k,1.,atol=1e-10)
        np.testing.assert_allclose([e,n],[h,-k],atol=1e-10)

def test_full_support_and_loo():
    g=sample()
    x=prepare(g,'JL')
    t=pairs(x,x,True,1)
    assert t['possible']==len(g)*(len(g)-1)//2
    assert t['n'][-1]==sum(t['n'][1:4])
    np.testing.assert_allclose(t['raw'][:,1],t['raw'][:,0]/4,equal_nan=True)
    np.testing.assert_allclose(t['raw'],t['parallel']+t['perpendicular'],equal_nan=True)
    f=t['east_n'][-1]/t['n'][-1]
    np.testing.assert_allclose(t['raw'][-1],f*t['east'][-1]+(1-f)*t['north'][-1])
    assert t['check']['relative_max']<1e-7
    # Explicit leave-one-block-out, with the entire pair touching the block removed.
    loo=[]
    for k in range(8):
        h=prepare(g[g.origin!=k],'JL')
        v=pairs(h,h,True,1)['raw'][-1]
        loo.append(v[1]-v[0])
    from scipy.stats import t as dist
    half=np.std(loo)*np.sqrt(7)*dist.ppf(.975,7)
    ci=t['errors']['origin']['main']['delta'][1]
    np.testing.assert_allclose(ci,np.diff(t['raw'][-1])+np.array([-half,half]),rtol=1e-10)

def test_balanced_block_replay():
    g=sample(kind='held')
    g['Je']=2.
    g['Jn']=-3.
    g['Le']=1.
    g['Ln']=-1.
    q=split(prepare(g,'JL'),4)
    np.testing.assert_allclose(q['rms'],np.sqrt([13,2]))
    np.testing.assert_allclose(q['half'],[13,2])
    np.testing.assert_allclose(q['center'],[0,0])

def test_paired_cross_and_sampling():
    g=sample()
    y=sample(kind='held');y.sid+=1000;y.ra+=.05
    x=prepare(g,'JL')
    ans=pairs(x,x,True,216,limit=1000)
    assert ans['probability']<1 and 850<ans['n'][:-1].sum()<1200
    combined=pd.concat([g,y],ignore_index=True)
    d=run(combined,'JLGH','new3')
    assert d['pairs']['Qgal']['possible']==len(g)*len(y)
    assert d['pairs']['QQ']['errors']['late']['vs_G']['delta'][2]==[0,0]
    assert d['fields']['Q']['cells']==8
    assert d['pairs']['QQ']['population'][0]['counts']==[5,10,20,50,100,300]
    assert d['pairs']['Gaia']==dict(possible=0)
    import json
    json.dumps(d,allow_nan=False)
