"""Offline receipt chain for the fixed-T validation. No catalogue access."""
from pathlib import Path
from hashlib import sha256
import json

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/summary'
SRC=ROOT/'src/deep_pm'
DATA=ROOT/'figures/v218'


def sha(p):
    return sha256(p.read_bytes()).hexdigest()


def path(n):
    return OUT/('v218_'+n+'.json')


def read(n):
    return json.loads(path(n).read_text())


def verify():
    root=read('field')
    assert root['sources']==[read('intake')['sha']]
    assert root['base']==read('intake')['base']==read('footprint')['anchor']
    assert read('intake')['footprint']==sha(path('footprint'))
    assert read('noise')['input']==read('audit_dev')['sha'][1]
    assert read('noise')['code']==sha(SRC/'stellar_floor_v218.py')
    assert read('sensitivity')['code']==sha(SRC/'stellar_scores_v218.py')
    models=read('noise')['model']
    audit={}
    for tag in ('dev','new','fresh','extra'):
        audit[tag]=q=read('audit_'+tag)
        row=read('summary_'+tag)
        assert sha(path('audit_'+tag))==row['inputs']['audit']
        assert sha(path('noise'))==row['inputs']['model']
        assert root['base']==q['sign']['base']
        assert sha(ROOT/'docs/protocol_v218.md')==q['sign']['protocol']
        if tag!='extra':
            assert q['flow']['max_dpm']==q['flow']['max_dcov']==0.
        else:
            assert q['sign']['source']==read('intake')['sha']
            assert q['sign']['field']==sha(path('field'))
            assert q['flow']['max_relative_J']<1e-4 and not q['flow']['active_reference_matches']
        for name,val in row['products'].items():assert val==sha(OUT/('v218_'+name))
        f=read('faint_'+tag)
        count=q['flow']['tasks']['pm']
        for sample,obj in f['support'].items():
            assert count.get(sample,0)==obj['primary']
        assert count['held']==f['held_all']['n']
        assert sum(count.values())==q['flow']['tracks']
        for k,v in read('scores_'+tag)['floors_mas'].items():assert v==models[k]
        assert q['sha'][1]==read('sensitivity')['stages'][tag]['sha']
    for name,source in [('01_coverage','plot'),('03_faint','external_plot'),('paired_positions_extra','pairs')]:
        meta=json.loads((DATA/(name+'.json')).read_text())
        code=sha(SRC/f'stellar_{source}_v218.py')
        assert code in json.dumps(meta),name
        for ext in ['pdf','png']:assert (DATA/(name+'.'+ext)).stat().st_size>10000
    costs=read('ledger')
    assert costs['open']==0 and costs['cpu']['charged']<=.45 and costs['gpu']['charged']==0
    inputs=sorted(x for x in OUT.glob('v218_*.json') if x!=path('proof'))
    files=inputs+sorted(DATA.glob('*.*'))
    return dict(production=root['base'],rows=sum(x['flow']['tracks'] for x in audit.values()),
                positions=sum(x['flow']['visits'] for x in audit.values()),
                files={str(x.relative_to(ROOT)):sha(x) for x in files},code=sha(Path(__file__)))


if __name__=='__main__':
    obj=verify()
    path('proof').write_text(json.dumps(obj,indent=2)+'\n')
    print(obj['rows'],obj['positions'],len(obj['files']))
