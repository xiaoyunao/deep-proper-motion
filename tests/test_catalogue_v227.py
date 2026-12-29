"""Read-back tests using toy partitions generated entirely in pytest's temporary directory."""
import json
import numpy as np
import pandas as pd
import pytest

from deep_pm.catalogue_v226 import sha
from deep_pm.catalogue_v227 import Catalogue, candidates, group, transport
from deep_pm.groups_v227 import examples


def _tile(ra, names):
    # One common 48-draw mode in E and independent variance 4, 9.
    z = np.arange(48, dtype=float) - 23.5
    z /= z.std(ddof=1)
    response = np.zeros((48,4))
    response[:,1] = z
    c = np.diag([1.,5.,1.,9.])
    a = pd.DataFrame(dict(physical_id=names,ra=ra,dec=10.,r=[21.,22.,23.],status='processed',
                          runs=[1,2,1],component=0,origin=names[0],pointlike=True,sd6=True,
                          star=.9,spec=False,competition=False,reference_used=False,held=False,
                          holdout_reference=False,E=1.,N=-2.,pmra=1.,pmdec=-2.,ve=5.,vn=9.,
                          layer_b=[True,False,True],layer_c=[True,False,False]))
    a['cov'] = [c.ravel()]*len(a)
    a['response'] = [response.ravel()]*len(a)
    return a


def _make(root, same=False, badpm=False):
    meta = dict(version='v2.27',parts={})
    for part,ra,names in [('a',359.95,['a0','a1','a2']),('b',.05,['b0','b1','b2'])]:
        if part=='b' and same:
            names[0]='a0'
        t = _tile(ra,names)
        if badpm:
            t['pmdec'] = -1.
        path = root/(part+'.parquet')
        t.to_parquet(path,index=False)
        meta['parts'][part] = dict(path=path.name,sha256=sha(path),n=len(t))
    entry = root/'release.json'
    entry.write_text(json.dumps(meta))
    entry.with_suffix('.sha256').write_text(sha(entry)+'\n')
    return entry


def test_query_selection(tmp_path):
    cat = Catalogue(_make(tmp_path))
    box = (359.,1.,10.,10.5)
    a = cat.query(bounds=box,columns=['pmra_error','pmdec_error','epoch','zero_applied'])
    assert len(a)==6 and not a.zero_applied.any() and (a.epoch==2015.5).all()
    np.testing.assert_allclose(a.pmra_error,np.sqrt(5))
    np.testing.assert_allclose(a.pmdec_error,3.)
    assert cat.query(bounds=(359.,1.,9.,10.)).empty
    assert len(cat.query(bounds=box,layer='B'))==4
    s = cat.query(physical_id=['b0','a1','b0','a0'],layer='C')
    assert s.physical_id.tolist()==['b0','a1','a0']
    assert s.status.tolist()==['processed','outside_selection','processed']
    assert cat.query(physical_id='absent').status.iat[0]=='not_processed'
    assert cat.query(physical_id='b1',partitions=['a']).status.iat[0]=='outside_selection'
    x = cat.query(bounds=box,quality=lambda t:candidates(t)&t.runs.gt(1),columns=['E'],batch_size=1)
    assert set(x.physical_id)=={'a1','b1'} and 'runs' not in x
    with pytest.raises(ValueError):
        cat.query()
    with pytest.raises(ValueError):
        cat.query(bounds=box,layer='D')


def test_signed_mean_and_rotation(tmp_path):
    rows = Catalogue(_make(tmp_path)).query(physical_id=['a0','b1'])
    mean = group(rows,[.5,.5])
    np.testing.assert_allclose(mean['independent'],np.diag([2.,4.5]))
    np.testing.assert_allclose(mean['shared'],np.diag([1.,0.]),atol=1e-14)
    np.testing.assert_allclose(mean['naive_se']**2,[2.5,4.5])
    np.testing.assert_allclose(mean['se']**2,[3.,4.5])
    diff = group(rows,[-1.,1.])
    np.testing.assert_allclose(diff['full'],np.diag([8.,18.]))
    np.testing.assert_allclose(diff['shared'],0.,atol=1.e-14)
    double = pd.concat([rows,rows])
    np.testing.assert_allclose(group(double,[.25]*4)['full'],mean['full'])
    with pytest.raises(ValueError,match='conflicting'):
        group(double.assign(E=[0.,1.,2.,3.]),[.25]*4)
    with pytest.raises(ValueError,match='network'):
        group(rows.assign(component=[0,1]),[.5,.5])
    rot = transport(rows.ra,rows.dec,(0.,10.))
    np.testing.assert_allclose(rot.transpose(0,2,1)@rot,[np.eye(2)]*2,atol=1e-13)
    v = np.einsum('ijk,ik->ij',rot,rows[['E','N']].to_numpy())
    np.testing.assert_allclose(group(rows,[-1.,1.],(0.,10.))['motion'],v[1]-v[0])
    with pytest.raises(ValueError,match='antipode'):
        transport([180.],[0.],(0.,0.))


def test_query_integrity(tmp_path):
    entry = _make(tmp_path)
    cat = Catalogue(entry)
    path = cat.bound('a')
    original = path.read_bytes()
    path.write_bytes(original+b'!')
    with pytest.raises(ValueError,match='changed partition'):
        cat.bound('a')
    path.write_bytes(original)
    assert len(cat.query(partitions=['a']))==3
    entry.write_text(entry.read_text()+' ')
    with pytest.raises(ValueError,match='signature'):
        Catalogue(entry)
    with pytest.raises(ValueError,match='cross-partition'):
        Catalogue(_make(tmp_path,same=True)).query(physical_id='a0')
    with pytest.raises(ValueError,match='ground motion'):
        Catalogue(_make(tmp_path,badpm=True)).query(physical_id='a0')


def test_examples(tmp_path):
    result = examples(Catalogue(_make(tmp_path)))
    assert result['candidates']==4
    assert result['single']==result['multiple']==2
    assert result['cross']['partitions']==2
    assert np.isclose(result['cross']['contrast']['weight'],0.)
    assert np.isclose(result['ordinary']['mean']['weight'],1.)


def test_signed_prefix_and_actual_position(tmp_path):
    from deep_pm.lookup_v227 import create
    entry = _make(tmp_path)
    info = json.loads(entry.read_bytes())
    for i,part in enumerate(['a','b']):
        path = tmp_path/info['parts'][part]['path']
        frame = pd.read_parquet(path)
        # Cross-partition collision in the first 48 bits, and a maximal key.
        frame['physical_id'] = ['a'*63+part, 'f'*63+('f' if i else '0'), str(i)*64]
        frame['actual_cell'] = (frame.ra.astype(int)+360*np.floor(60*(1+np.sin(np.radians(frame.dec))))).astype(int)
        frame.to_parquet(path,index=False)
        info['parts'][part]['sha256']=sha(path)
    info['lookup']=create(tmp_path,info['parts'])
    entry.write_text(json.dumps(info))
    entry.with_suffix('.sha256').write_text(sha(entry))
    cat=Catalogue(entry)
    assert cat.query(physical_id='a'*64).partition.tolist()==['a']
    assert cat.query(physical_id='f'*64).partition.tolist()==['b']
    assert cat.query(physical_id='a'*63+'0').status.iat[0]=='not_processed'
    assert len(cat.query(bounds=(359.,1.,10.,10.5)))==6
    assert len(cat.query(bounds=(0.,1.,10.,10.5)))==3
    path=tmp_path/info['lookup']['physical']['aa'][0]
    path.write_bytes(path.read_bytes()+b'!')
    with pytest.raises(ValueError,match='index checksum'):
        cat.query(physical_id='a'*64)
