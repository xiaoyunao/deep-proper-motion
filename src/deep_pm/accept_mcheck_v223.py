"""Cold read of held DR3 HPM recovery. No imports from the production scorer."""
from pathlib import Path

import numpy as np
import pandas as pd

from .io import digest, read_summary


def check_ok(ok, name):
    if not ok:
        raise ValueError('HPM cold read: ' + name)


def keyed(frame):
    if 'physical_id' in frame:
        frame=frame.set_index('physical_id')
    check_ok(frame.index.is_unique and not frame.index.hasnans,'duplicate or missing identity')
    return frame


def derive(scored, archive, eligibility, revised):
    """Reconstruct all recorded denominators; independently re-score signed revised J."""
    out=keyed(scored)
    hist=keyed(archive.loc[archive.stage=='adopted'])
    native=keyed(eligibility)
    motion=keyed(revised)
    for frame in (hist,native):
        check_ok(len(frame)==len(out) and out.index.isin(frame.index).all(),'changed held identity')
    a=hist.reindex(out.index)
    b=native.reindex(out.index)
    opp=(a.surveys==2)&(a.years>=3)
    raw=opp&(b.n>=4)&(b.surveys==2)&(b.comps==1)&(b.years>=3)
    owners=(out.ground_id==a.ground_id)|(out.ground_id.isna()&a.ground_id.isna())
    check_ok(owners.fillna(False).all(),'different majority')
    check_ok((out.opportunity==opp).all() and (out.native==raw).all(),'different opportunity')
    check_ok((out.old==a.recovered).all() and (out.speed==a.speed).all(),'different baseline')
    potential=opp&(a.surveys_found==2)&(a.years_found>=3)&(a.hits*5>=a.possible_hits*4)&(
        a.hits>a.second.fillna(0))
    err=out.error.copy()
    idx=out.ground_id.isin(motion.index)
    check_ok(idx.any(),'no revised identities')
    z=motion.reindex(out.ground_id.loc[idx])
    update=np.hypot(z.pm_e.to_numpy()-a.pm_e.loc[idx].to_numpy(),
                    z.pm_n.to_numpy()-a.pm_n.loc[idx].to_numpy())
    check_ok(np.isfinite(update).all() and np.allclose(err.loc[idx],update,rtol=1e-10,atol=1e-10),
             'different revised J vectors')
    err.loc[idx]=update
    ok=(potential&(err<=np.maximum(10.,a.speed*.15))).fillna(False)
    check_ok((out.pass_J==ok).all() and not (out.pass_high&~ok).any(),'recovery')
    check_ok(a.speed.between(50,2000).all(),'speed')
    speed=np.searchsorted([100,300,1000],a.speed,side='right')
    result=dict(held=len(out),searchable=int(opp.sum()),native=int(raw.sum()),
                direct_revised=int(idx.sum()),direct_revised_pass=int((idx&ok).sum()),bins=[])
    for k in range(4):
        sel=opp&(speed==k)
        result['bins'].append([int(sel.sum()),int((sel&out.old).sum()),
                               int((sel&ok).sum()),int((sel&out.pass_high).sum())])
    return result


def check(b):
    """Read b/v2.23 and the retained source receipts. No new queries to the wide parent."""
    b=Path(b)
    here=b/'v2.23'
    j=b/'v2.12'
    meta=read_summary(here/'receipts/motion.json')
    def verify(path,sha):
        check_ok(digest(path)==sha,'signature mismatch '+path.name)
        return path
    release=read_summary(verify(j/'release.json',meta['signed']['release']))
    reg='production/private_state_manifest.json'
    index=read_summary(verify(j/reg,release['inputs'][reg]))
    signed=verify(j/'production/delta/motion.parquet',index['files']['motion.parquet'])
    f=verify(here/'private_motion.parquet',meta['private_sha'][''])
    eligible=verify(b/'v2.9/private_eligible.parquet',meta['signed']['eligible'])
    held=verify(b/'v2.9/adopted/v2.8/adoption/science/private_held_dr3.parquet',meta['signed']['held'])
    cols=['physical_id','stage','ground_id','speed','pm_e','pm_n','recovered','surveys','years',
          'surveys_found','years_found','possible_hits','hits','second']
    result=derive(pd.read_parquet(f),pd.read_parquet(held,columns=cols),pd.read_parquet(eligible),
                  pd.read_parquet(signed,columns=['physical_id','pm_e','pm_n']))
    check_ok([result[k] for k in ('held','searchable','native')]==[402911,275079,270064],
             'locked opportunity')
    for band,row in zip(['50–100','100–300','300–1000','1000–2000'],result['bins']):
        rec,=[q for q in meta['speed'] if q['parent']=='opportunity' and q['speed']==band]
        check_ok(row==[rec['n'],rec['old'],rec['j']['k'],rec['high']['k']],band)
    return result
