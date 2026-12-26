import pandas as pd
import numpy as np
from deep_pm.stellar_final_v216 import split, cross, endpoint

def test_embargo():
    f=pd.DataFrame({'sid':[1,1,2],'group':['SDSS:1:4','SDSS:2:1','SDSS:3:3'],'kind':'APO/r'})
    g=pd.DataFrame({'sid':[4,4],'group':['SDSS:8:2','SDSS:1:2'],'kind':'APO/r'})
    _,keep,n=next(split(f,g,True))
    assert keep=={2} and n==2
    train=pd.DataFrame(dict(sid=range(100,401),Jnoise=[np.ones(10)]*301))
    f=pd.DataFrame(dict(sid=train.sid,group='SDSS:30:3',kind='APO/r'))
    target=pd.DataFrame(dict(sid=[4],sample='test',triplet=True))
    for m in 'JLGA':
        target[m+'e']=target[m+'n']=.5
        target[m+'cov']=[np.eye(2).ravel()]
        target[m+'components']=[np.zeros(24)]
    result=cross(train,target,f,g,True)
    assert result[0]['L']['original'][0]==1
    g['a0']=g['a3']=1.
    g['a1']=g['a2']=0.
    g.loc[1,'kind']='DECam/r'
    tab=pd.DataFrame(dict(Gx=[2.,4.],Gy=0.,Ax=1.,Ay=0.),index=g.group)
    assert endpoint(target,g,tab)['test']['relative_mas'][0]==2.
