"""Independent native check in one previously selected source core per section.
Order SHA(core), selected before inspecting the measurement outcomes. Never replace.
"""
import os,json,hashlib
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from io import BufferedReader
import numpy as np
import pandas as pd
from astropy.time import Time
from scipy.spatial import cKDTree
from deep_pm.production_targets_v27 import registry
from deep_pm.unified_trial_v27 import CheckedInput
from test_v228_pairs import sha
from v228_reverse import S,sky
b=Path(os.environ['b']);v=Path(os.environ['v']);dest=v/'trace'
assert __debug__ and os.getenv('SLURM_JOB_ID')
assert sha(dest/'target.parquet')==(dest/'target.sha').read_text()
data=pd.read_parquet(dest/'target.parquet')
key=lambda core:hashlib.sha256(core.encode()).hexdigest()[:24]
sections=data[data.series=='v230'].groupby('section')
jobs=[]
for sec,f in sections:
    c=min(f.core,key=key)
    jobs.append((c,f[f.core==c],sec))
reg={e['core']:e for e in registry(b/'v2.4/joint')[0]}
def one(task):
    c,d,sec=task
    signed=reg[c]
    src=Path(signed['source']); manifest=src/'run_manifest.json'
    assert sha(manifest)==signed['source_receipt_sha256']
    m=json.loads(manifest.read_text())
    expected={k:v for versions in m['stages'].values() for stage in versions[-1:] if stage['state']=='completed' for k,v in stage['outputs'].items()}
    cache=dest/key(c)
    vf=cache/'visits.parquet'
    assert sha(vf)==json.loads((cache/'proved.json').read_text())['visits.parquet']
    x=pd.read_parquet(vf)
    det=x[(x.survey=='NSC')&x.q.isin(d.q)].drop(columns=['flags'],errors='ignore').copy()
    det['archive_id']=det.detection_id.str.slice(4).str.split('@').str.get(0)
    raw=src/'nsc_object.csv'
    summary=dict(region=sec[0],role=sec[2:],objects=len(d),stored=len(det),has_file=int(raw.exists()))
    if not raw.exists():return summary
    tree=cKDTree(sky(d.ra.values,d.dec.values))
    kept=[]
    stream=CheckedInput(raw)
    keys='measid exposure ccdnum mjd ra dec filter flags raerr decerr'.split()
    with BufferedReader(stream,buffer_size=2**20) as fd:
        for z in pd.read_csv(fd,usecols=keys,dtype={'measid':str,'exposure':str},chunksize=120000,low_memory=False):
            ok=np.isfinite(z.ra+z.dec)
            g=z[ok]
            dist,i=tree.query(sky(g.ra.values,g.dec.values),distance_upper_bound=.5/S)
            idx=np.flatnonzero(dist<=.5/S)
            if len(idx):
                part=g.iloc[idx].copy()
                part['q']=d.q.to_numpy()[i[idx]]
                kept.append(part)
    assert stream.hash.hexdigest()==expected[raw.name]
    if not kept:return dict(**summary,native=0,linked=0)
    a=pd.concat(kept,ignore_index=True)
    a['exposure_id']='NSC:'+a.exposure
    j=a.merge(det,left_on=['q','measid','exposure_id'],right_on=['q','archive_id','exposure_id'],validate='1:1')
    good=j.mjd.between(50000,62000)
    if len(j):
        # Input UTC evaluated independently using TAI-UTC steps from the archived date.
        utc=j.mjd.to_numpy(float)
        tt=utc+(32.184+np.select([utc>=57754,utc>=57204,utc>=56109,utc>=54832],[37.,36.,35.,34.],default=33.))/86400
        valid=good&j.ok_t
        err=(abs(tt[valid]-j.loc[valid,'observation_time'])*86400).max() if valid.any() else np.nan
        mismatch=(j.ccdnum.ne(pd.to_numeric(j.detector_id,errors='coerce'))|j['filter'].ne(j.band)|j['flags'].fillna(-1).ne(j.quality_flags.fillna(-1)))
        return dict(**summary,native=len(a),linked=len(j),mismatch=int(mismatch.sum()),raw_utc_valid=int(good.sum()),
                    tt_valid=int(j.ok_t.sum()),max_seconds_error=err,physical_accepted=int(j.usable.sum()))
    return dict(**summary,native=len(a),linked=0)
with ThreadPoolExecutor(min(3,int(os.environ.get('NCPU','2')))) as ex:
    out=pd.DataFrame(ex.map(one,jobs))
(v/'public/trace').mkdir(exist_ok=True,parents=True)
out.to_csv(v/'public/trace/nsctime.csv',index=False)
ver=[json.loads(p.read_text()) for p in dest.glob('*/receipt.json')]
commits=pd.DataFrame(ver).groupby('commit').size().reset_index(name='cores')
commits.to_csv(v/'public/trace/source_versions.csv',index=False)
print(out.to_string(index=False))
