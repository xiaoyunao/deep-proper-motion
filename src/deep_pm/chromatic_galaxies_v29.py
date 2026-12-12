"""Production galaxy sample. The v2.7 locus veto is deliberately *not* used."""
import os
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from .chromatic_visits_v29 import geometry
from .chromatic_model_v29 import features,offset,support,regress
from .production_targets_v27 import context
from .io import digest,read_summary,save_json

def run(b):
    root=b/'v2.9'
    p=b/'v2.7/paired/visits.parquet'
    manifest=read_summary(b/'v2.7/public/v27_reference_trial_intake_summary.json')
    assert digest(p)==manifest['visit_sha']
    groups,models,version,_=context(b)
    assert version==read_summary(root/'inventory.json')['reference']
    print('HLC',pd.read_parquet(b/'v2.4/joint/assessment/s82/private_pairs.parquet',columns=['identity','se_e','se_n']).shape)
    gaia=Path('/global/cfs/cdirs/cosmo/data/gaia/dr3/fits')
    with fits.open(next(gaia.glob('GaiaSource_*.fits'))) as h:
        print('DR3 available',h[1].columns.names[:40],flush=True)
    f=pd.read_parquet(p)
    assert not f.detection_id.duplicated().any()
    f=f.loc[f.native_good & f.time_scale.eq('TT') & f.group.isin(groups)].copy()
    f['physical_id']='gal:'+f.reference.astype(str)
    f['role']=np.where(f.is_holdout,'held','train')
    f['sample']='galaxy'
    early=f.survey.eq('SDSS')
    f['ri']=f.psf_ri.where(early)
    f['gi']=f.color.where(early)
    f['r']=f.physical_id.map(f.loc[early & f.magnitude.between(12,30)].groupby('physical_id').magnitude.median())
    # Galaxy intake already carries W0 errors. Remove its variance before using
    # the common training-weight formula. These weights never enter source fits.
    for c,long in [('sigma_e','sigma_east_mas'),('sigma_n','sigma_north_mas')]:
        f[long]=np.sqrt(np.maximum(0.,f[c]**2-2500))
    orig=f.set_index('detection_id')['group']
    f=f.drop(columns=['component'])
    f=geometry(f,groups,models)
    assert (f.group.to_numpy()==f.detection_id.map(orig).to_numpy()).all()
    f=offset(features(f),models)
    out=root/'private_galaxies_cg.parquet'
    f.to_parquet(out,index=False)
    tr=f.loc[~f.is_holdout]
    table=support(tr)
    print(table,flush=True)
    kinds=table.index[table.fit].tolist()
    fit,_=regress(tr,kinds,'dcr',within_band=True)
    save_json(root/'galaxies_cg.json',dict(reference=version,visits=digest(p),sha=digest(out),
        train=tr.physical_id.nunique(),held=f.loc[f.is_holdout].physical_id.nunique(),within_band=fit,
        support=table.reset_index().replace({np.nan:None}).to_dict('records')))

if __name__=='__main__':
    assert os.environ.get('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
