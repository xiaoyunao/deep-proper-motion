import json,runpy
from pathlib import Path
import numpy as np
import pytest
from deep_pm import stellar_pair_v222 as h
R=Path(__file__).parents[1]
ops=runpy.run_path(str(R/'scripts/v222-choice.py'))
data=ops['data']

def test_rank():
    rank=ops['rank']
    t=dict(active=True,position=True,motion=True,secondary=True,error=True)
    assert rank({})==('T',False)
    rows={'T':t.copy(),'T10':dict(t,saving=True)}
    assert rank(rows)==('T10',True)
    rows['T10']['error']=False
    assert rank(rows,True)==('T',True)
    for label in ('Hfree','HGaia'):
        rows[label]=dict(t,weakest=5,lower=dict(T=1,gal=2,T10=3))
        assert rank(rows)==('Hfree',True)
    rows['Hfree']['active']=False
    assert rank(rows)==('HGaia',True)
    x=dict(candidate='T',independent=True,stellar=True,representative=True,gain={'J':1},**t)
    assert ops['confirm']('T',True,x)=='T'
    for flag in ['active','independent','error','position','stellar','motion','representative']:
        assert ops['confirm']('T',True,dict(x,**{flag:False}))=='J'
    assert ops['confirm']('T',True,None)=='J'
    assert ops['confirm']('T10',True,x)=='J'

def test_step():
    t=np.arange(4)-1.5
    g=np.eye(6)-np.ones((6,6))/6
    A,L,_=h.cross(g,t)
    for v in (np.array([2,-3]),np.array([-1,0])):
        np.testing.assert_allclose(L@g@(A@v+42),v,atol=1e-12)
    with pytest.raises(ValueError):h.cross(g,t*0)

def test_history():
    assert data('pilot')['lock']==[json.loads((R/f'results/summary/v{i}_lock.json').read_text())['source'] for i in [220,221]]
    first=data('dev')
    assert any(q['accepted'] for q in first['frames'])
    assert any(not q['accepted'] for q in first['frames'])
    for k in ['dev','eval','inside','outside']:
        for u in data(k)['records']:
            assert max(u['previous'].values())==0 and u['linear']<1e-6
    for k in ['dev','eval']:
        d=data('inject_'+k)
        assert not sum(a['failed'] for a in d['fd'].values())
        assert any('T10' in key for key in d['fd'])
        assert all(a['ci'][0][0]>=.98 and a['ci'][1][0]<=1.02 for key,a in d['motion'].items() if 'mismatch' not in key)
        assert data('errors_'+k)['point_delta']==0
    assert data('stats_eval')['pm']['QSO22']['allruns']['n']>5

def test_resource():
    within=runpy.run_path(str(R/'scripts/v222-submit.py'))['within']
    assert not within(.8,0,0,.06,pilot=True)
    assert not within(.8,.65,.02,.05)
    assert within(.8,.65,.02,.05,final=True)
    assert not within(.8,.7,.08,.03,final=True)

def test_release_and_aliases():
    record=data('solution')
    ids=data('identity')
    assert ids['A']==[5995,5995] and ids['B']==[1634,1634] and not ids['gaia_shared']
    assert ids['possible'][-1]==0 and ids['prior'][-1]==463
    assert record['selected']=='J' and record['errors']=='E0'
    assert record['independent_C']=={'21':0,'22':0}
    assert record['master']==data('scope')['release']
    assert sum(data('proof_'+k)['first'] for k in record['products'])==1789
    for k,v in record['products'].items():
        proof=data('proof_'+k)
        assert not proof['failures'] and proof['prior']['cov4']<1e-9
        assert proof['index']==v['index'] and proof['prior']['weight']==0
        assert data('audit_'+k)['point_delta']==0
        assert all(max(g['fd'])<1e-5 for group in data(k)['frames'] for g in group['accepted'])
    for name,sha in record['receipts'].items():
        assert ops['digest'](R/'results/summary'/name)==sha
    assert not data('ledger')['open'] and data('ledger')['cpu']['charged']<.45

def test_confirmation_gates():
    for label in ['T10','Hfree','HGaia']:
        c=dict(candidate=label,active=True,independent=True,position=True,error=True,
               motion=True,stellar=True,representative=True,noninferior=True,
               gain={'J':1,'T':2,'gal':3})
        assert ops['confirm'](label,True,c)==label
        assert ops['confirm'](label,False,c)=='J'
        c['noninferior']=False
        c['gain']['gal']=0
        assert ops['confirm'](label,True,c)=='J'
