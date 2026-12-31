"""Fresh-process audit. Invoke with public trace directory only for cold readback."""
import os,sys,json,hashlib
from pathlib import Path
import numpy as np
import pandas as pd

def audit(out):
    get=lambda k:pd.read_csv(out/(k+'.csv'))
    x=get('epoch_loss').iloc[0]
    assert x.events==191 and x.identities==140 and x.tt_missing==191 and not x.early_in_fit
    assert get('epoch_regions').n.sum()==147 and get('epoch_band').events.sum()==191
    st=get('stage')
    assert (st.entered==st.passed+st.rejected+st.unknown).all()
    np.testing.assert_allclose(st.weighted_input,st.weighted_pass+st.weighted_reject+st.weighted_unknown)
    h=st[st.step.eq('det')].groupby('survey').initial.sum()
    assert h.nunique()==1 and h.iloc[0]==get('sampling').n.sum()
    f=get('rates')
    assert (f.n_true<=f.n).all() and (f.frac.between(-1e-10,1+1e-10)).all()
    np.testing.assert_allclose(f.frac,f.wt_true/f.wt_sum)
    whole=f[f.panel.eq('all')].pivot(index=['region','band'],columns='metric',values='frac')
    for arm in ['s','n']:
        np.testing.assert_allclose(whole[arm+'_det'],whole[arm+'_good']+whole[arm+'_rejected'],atol=1e-9)
        miss=whole[arm+'_off']+whole[arm+'_blank']+whole[arm+'_det']
        assert ((1-miss)<=whole[arm+'_unknown']+1e-8).all()
    v=get('difference').pivot(index=['region','band'],columns='metric',values='estimate_pp')
    np.testing.assert_allclose(v.D,v.drop(columns='D').sum(axis=1),atol=1e-8)
    np.testing.assert_allclose(v.loc['HL',0],v.loc['H',22]-v.loc['L',22]-v.loc['H',21]+v.loc['L',21],atol=1e-8)
    for k in [('H',21),('H',22),('L',21),('L',22)]:
        assert abs(v.loc[k,'D']-100*(whole.loc[k,'tok']-whole.loc[k,'xok']))<1e-8
    print('trace cold readback OK',int(h.iloc[0]),round(v.loc[('HL',0),'D'],5))

def reread(root,out):
    # Direct SAS read, independent of normalize and the production pairing.
    from astropy.io import fits
    from deep_pm.chromatic_visits_v29 import SDSS
    from deep_pm.unified_selection_v27 import physical_row
    old=pd.read_parquet(Path(os.environ['b'])/'v2.29/attr/early.parquet')
    old=old[(old.quad=='onlyX')&(old.first_reason=='SINGLE_NSC')]
    visits=[]; positive=[]
    for core in old.core.unique():
        p=root/hashlib.sha256(core.encode()).hexdigest()[:24]
        f=pd.read_parquet(p/'visits.parquet')
        visits.append(f[f.old_exact])
        positive.append(pd.read_parquet(p/'positive.parquet'))
    z=pd.concat(visits,ignore_index=True)
    y=pd.concat(positive,ignore_index=True)
    assert z.detection_id.nunique()==len(z)==191
    assert old.set_index('q').nmeas.fillna(0).astype(int).to_dict()==z.groupby('q').size().reindex(old.q,fill_value=0).to_dict()
    x=z.groupby(['run','camcol','field'])
    n=0; good=0; rbad=0; maxdelta=0.
    for (r,c,f),u in x:
        r,c,f=map(int,(r,c,f))
        path=SDSS/'photoObj/301'/str(r)/str(c)/f'photoObj-{r:06d}-{c}-{f:04d}.fits'
        with fits.open(path,memmap=True) as hdul:
            t=hdul[1].data
            keys={int(k):i for i,k in enumerate(t['ID'])}
            for row in u.itertuples():
                run,camera,field,idx=physical_row(row.detection_id)
                assert (run,camera,field)==(r,c,f)
                i=keys[idx]
                dt=t['TAI'][i,2];rref=not (t['OFFSETRA'][i,2] or t['OFFSETDEC'][i,2])
                assert (rref==(row.ref_r==True)) and (not np.isfinite(row.observation_time))
                rbad+=int(not rref)
                if np.isfinite(dt):
                    maxdelta=max(maxdelta,abs(dt-row.tai_r))
                    assert abs(dt-row.tai_r)<.001
                good+=int(rref and 4e9<=dt<=6e9)
                n+=1
    assert n==191 and good==0
    report=dict(n_early=n,n_ref_unverified=rbad,valid_and_verified=good,max_seconds_tai_difference=float(maxdelta),direct_fields=x.ngroups,n_ctrl=len(y))
    (out/'independent_check.json').write_text(json.dumps(report,indent=2))
    print(report)
if __name__=='__main__':
    if len(sys.argv)==2:audit(Path(sys.argv[1]))
    else:
        assert os.environ['SLURM_JOB_ID']
        v=Path(os.environ['v'])
        audit(v/'public/trace')
        reread(v/'trace',v/'public/trace')
