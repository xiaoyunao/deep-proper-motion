"""Bind frozen model parameters and signed role ledgers to the accepted private J solution."""
from pathlib import Path
import hashlib,json
R=Path(__file__).resolve().parents[1]
S=R/'results/summary'
def load(k):return json.loads((S/f'v221_{k}.json').read_text())
def build():
    release=json.loads((S/'v212_release.json').read_text())
    choice=load('choice')
    assert not choice['eligible'] and not choice['gate']['start']
    packet={}
    for stage in ('dev','eval','inside','outside'):
        note=load('J_'+stage)
        proof=load('proof_'+stage)
        assert note['stamp']==proof['index'] and not proof['failures']
        assert note['source']==(load('pilot')['lock'] if stage in ('dev','eval') else load('lock'))['source']
        assert note['n']==proof['n']
        packet[stage]=note
    return dict(version='2.21',selected='J',weights='W',frozen='6b47059',baseline='38686b07',
        query=release['query'],master=load('pilot')['lock']['release'],parameters=release['inputs']['production/reference.json'],
        coefficients='v2.12 production/reference.json via stellar_work_v220.old.prod.CTX[2]',
        epoch=2015.5,sky='ICRS',units=['deg','mas/yr','mas and mas/yr for covariance'],
        spatial={'global':'joint galaxy groups','SDSS_local':False,'NSC_local':False},
        response=dict(bands=['DECam/g','DECam/r','DECam/z'],point=['DCR','east_color','east_magnitude','north_magnitude'],
            galaxy=['DCR'],additional_SDSS_DCR=0,pivot_gi=.7,pivot_r=21,sec_z=[1,5],gi=[-1,4],r=[16,23.5],
            fallback='no direct shift for unsupported terms; retain global group offset'),
        fit=dict(irls=8,law='min(1,6/(4+d2))',floor_mas=50,draws=48,full_covariance=True,gaia_target_prior=False),
        tracks=sum(a['n'] for a in packet.values()),visits=sum(a['visits'] for a in packet.values()),products=packet,
        code={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted((R/'src/deep_pm').glob('stellar_*v221.py'))})
if __name__=='__main__':(S/'v221_solution.json').write_text(json.dumps(build(),indent=2)+'\n')
