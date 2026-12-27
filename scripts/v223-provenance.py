"""Read-only comparison of effective terms in the issued model and the decision record."""
import json
from hashlib import sha256
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'results/summary'
def read(n):return json.loads((D/(n+'.json')).read_bytes())
def stamp(p):return sha256(p.read_bytes()).hexdigest()
def validate():
    sol=read('v222_solution')
    prior=read('v212_release')
    lock=read('v212_lock')
    idx=read('v223_identity')
    assert stamp(D/'v212_release.json')==sol['master']==read('v223_plan')['master']
    assert prior['inputs']['production/reference.json']==sol['parameters']
    assert prior['inputs']['lock.json']==stamp(D/'v212_lock.json')
    assert sol['response']['values']==lock['model']
    assert stamp(ROOT/'docs/protocol_v223.md')==read('v223_plan')['protocol']
    assert sol['fit']['draws']==48 and sol['fit']['floor_mas']==50
    assert sol['fit']['irls']==8 and not sol['fit']['gaia_target_prior']
    assert sol['errors']=='E0' and not sol['absolute_faint_group_certified']
    assert len(sol['response']['values']['coefficient'])==15
    assert idx['counts']['rows']==prior['rows'] and idx['counts']['solved']==prior['finite']
    for name,h in sol['code'].items():assert stamp(ROOT/'src/deep_pm'/name)==h
    for name,h in sol['receipts'].items():assert stamp(D/name)==h
    output={key:sol[key] for key in ['master','parameters','fit','roles','errors','approval','axis_order','absolute_faint_group_certified']}
    output.update(lock=prior['inputs']['lock.json'],decision=stamp(D/'v222_solution.json'),
                  protocol=stamp(ROOT/'docs/protocol_v223.md'),index=idx['index_sha'],
                  terms=sol['response']['values']['terms'],mask=sol['response']['mask'],
                  comparison='full equality including coefficient, noise, covariance, reference_shift and both parents',
                  decision_receipts=len(sol['receipts']),components=idx['references'],count=idx['counts'])
    (D/'v223_provenance.json').write_text(json.dumps(output,indent=2)+'\n')
if __name__=='__main__':validate()
