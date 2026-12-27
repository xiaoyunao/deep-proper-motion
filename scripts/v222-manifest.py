"""One final configuration. Existing immutable J states with signed synchronous overlays."""
from pathlib import Path
import runpy,hashlib,json
R=Path(__file__).resolve().parents[1]
S=R/'results/summary'
ops=runpy.run_path(str(R/'scripts/v222-choice.py'))
get=ops['data']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def build():
    plan=get('choice')
    record=get('scope')
    assert record['blocks']['22']==0 and get('identity')['prior'][-1]>0
    for label,value in plan['inputs'].items():assert sha(ops['file'](label))==value
    decision=ops['confirm'](plan['candidate'],plan['eligible'],None)
    assert decision=='J'
    out=json.loads((S/'v221_solution.json').read_text())
    assert out['master']==record['release'] and out['selected']==decision
    out.update(version='2.22',baseline='b98916a',protocol='bc21678',frozen='d55785a',errors='E0',
        approval='current production retained, no new footprint release',
        absolute_faint_group_certified=False,independent_C=record['blocks'],trial_only=['T10','T01','T','Hgal','Hfree','HGaia','E1'],
        scope='v2.12 coverage and masks unchanged. Frozen panel restricted to signed joint tracks',
        roles={'frame':'stationary training galaxies','QSO':'historical point coefficients; withheld evaluation',
               'Gaia':'external only in adopted estimator','NGC5466':'group test only'},
        reference_members='production/reference.json; four connected components',
        axis_order=['east_mas','pmra_cosdec_masyr','north_mas','pmdec_masyr'])
    out['response'].update(chromatic_variance=[0,.25],r_uncertainty=[0,.5],
            mask='SDSS mean morphology score >0 or absent SDSS and NSC mean >0; DCR requires geometry and colour; L colour; M magnitude',
            values=get('colour')['actual'])
    out['fit'].update(position='SDSS independent run r, NSC all originally supported epochs',weight='original W, native EN covariance with forward Jacobian',
              exposure_group='run:camcol or NSC exposure',terms=['SDSS','NSC','joint_reference_and_coefficients','source_photometry'])
    for stage,z in out['products'].items():
        a=get('proof_'+stage);b=get('audit_'+stage)
        assert not a['failures'] and a['n']==z['n'] and a['release']==out['master']
        assert a['prior']['cov4']<1e-5 and a['prior']['weight']<1e-5
        assert z['source']==get('pilot')['lock'][int(stage in ['inside','outside'])]
        assert b['point_delta']==0 and b['earliest_psd']>0
        z.update(index=a['index'],row_state_hash=b['shared_state_and_weight_sha'],common='full.npz:Jresponse, 48 synchronized signed responses',
               flags='src: role, runs, nights, edge, T10app, T01app, R; pm: label=J; full.npz: Jwt, Jcov',
               root='stable' if stage in ('eval','inside') else 'base')
    out['code']={p.name:sha(p) for p in sorted((R/'src/deep_pm').glob('stellar_*v222.py'))}
    out['receipts']={p.name:sha(p) for p in sorted(S.glob('v222_*.json')) if p.stem!='v222_solution'}
    return out
if __name__=='__main__':ops['write']('solution',build())
