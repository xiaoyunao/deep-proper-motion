import json

import numpy as np
import pandas as pd
import pytest

from deep_pm.stellar_faint_v218 import run


def sample():
    rows=[]
    for block in range(6):
        for label in ['QSO','held','HLC']:
            for r in ([np.nan] if label=='held' else [20.4,22.4]):
                for i in range(3):
                    # Each group has a large shared offset. The added residual
                    # is specific to faint HLC on top of a common faint term.
                    e=2*block+(r>22)
                    rows.append(dict(physical_id=len(rows),sid=len(rows),origin=block,early=block,
                          late=block,pointlike=i!=0,sample=label,joint=True,zone=3,strict=True,
                          mode='joint_multi_epoch',span=15.,r=r,refmag=r+.7,
                          Je=e,Jn=0.,Te=e+(r>22 and label=='HLC')*(block+1),Tn=0.,
                          Jse=2.,Jsn=11. if i==0 else 1.,Tse=1.,Tsn=1.,error_e=4.,error_n=2.))
    return pd.DataFrame(rows)


def test_same_origin_differences():
    a=run(sample(),'dev')
    json.dumps(a,allow_nan=False)
    h=a['samples']['HLC']['22']
    assert h['sensitivity']['high_J']['n']==6
    assert h['sensitivity']['pointlike']['n']==12
    assert h['raw']['n']==18 and h['raw']['T']['bias']==[9.5,0.]
    q=h['contrasts']
    assert q['vs_20']['value']==[[1.,0.],[4.5,0.]]
    assert q['vs_held_all']['value']==q['vs_20']['value']
    c=q['vs_20_minus_QSO']
    assert c['value']==[[0.,0.],[3.5,0.]] and c['blocks']==6
    assert c['origin']['delta_ci']==c['early']['delta_ci']==c['late']['delta_ci']
    assert c['origin']['delta_ci'][0][0]<3.5<c['origin']['delta_ci'][1][0]
    z=a['external_mag']['HLC']
    assert z['migration'][3][4]==z['raw']['23']['n']==18
    assert a['support']['GPS1+']['primary']==0


def test_unavailable_external_and_missing_blocks():
    f=sample().drop(columns='refmag')
    f=f[f.origin<4]
    a=run(f,'extra')
    assert a['external_mag']['HLC']['finite']==0
    assert 'ci' not in a['samples']['HLC']['22']['contrasts']['vs_20']['origin']
    with pytest.raises(ValueError):run(pd.concat([f,f]),'extra')
