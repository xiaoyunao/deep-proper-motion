import pandas as pd
import numpy as np
from deep_pm.stellar_scores_v218 import triples,compare


def test_same_star_fixed_colour_validation():
    y=pd.DataFrame(dict(sid=np.repeat(range(14),5),origin=np.repeat(np.arange(14)%6,5),
                   group=list("abcde")*14,night=list("11122")*14,
                   kind=["Cam/r","Cam/g","Cam/r","Cam/g","Cam/r"]*14,x=0.,y=0.,
                   raw_e=9.,raw_n=10.,common=[np.zeros(96)]*70,gradient=[np.zeros(14)]*70))
    y.loc[y.night=='2',['x','y']]=20.
    for name,ix in triples(y).items():
        a,b,c=ix.T
        assert len(a)==14 and (a!=b).all()
        assert (y.kind.to_numpy()[b]==y.kind.to_numpy()[c]).all()
        assert (y.kind.to_numpy()[a]==y.kind.to_numpy()[b]).all()==(name=='same_band')
        assert compare(y,ix)['ci'][0]>0
