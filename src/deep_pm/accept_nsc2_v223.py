"""Non-selective audit of the tiny, extreme NSC comparison with joint two-epoch J.
No catalogue, pair or coefficient edits. Read only previously accepted physical IDs.
"""
import os,time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from hashlib import sha256
import duckdb
import numpy as np
import pandas as pd
from .io import digest,read_summary,save_json

def quant(x):
    a=np.asarray(x,dtype=float)
    return np.percentile(a,[16,50,68,84]).tolist() if len(a) else None

def stats(g):
    z=np.hypot(g.nsc_pm_e,g.nsc_pm_n)
    e=np.hypot(g.nsc_se_e,g.nsc_se_n)
    out=dict(n=len(g),pm=quant(z),err=quant(e),ratio=quant(z/e),over1000=int((z>1000).sum()),
             special=int(g[['nsc_pm_e','nsc_pm_n','nsc_se_e','nsc_se_n']].abs().isin([999,9999,99999]).any(axis=1).sum()))
    ok=g.deltamjd.notna()
    a=g[ok]
    out.update(archive=len(a),days=quant(a.deltamjd),ndet=quant(a.ndet),under1d=int((a.deltamjd<1).sum()),
               under10d=int((a.deltamjd<10).sum()),two=int((a.ndet==2).sum()),
               displacement_mas=quant(z[ok]*a.deltamjd/365.25),
               over1000_under10d=int(((z[ok]>1000)&(a.deltamjd<10)).sum()))
    return out

def get_sample(b):
    from .exposure_catalogues import inside
    w=b/'v2.23'
    joined=read_summary(w/'quality_join.json')
    master=w/'private_quality_frozen.parquet'
    spectra=b/'v2.9/adopted/v2.8/adoption/science/private_spectra.parquet'
    # This auxiliary check consumes signed products already verified on creation and at final replay.
    assert digest(spectra)==joined['inputs']['spectra']
    with duckdb.connect() as db:
        db.execute("set threads=3;set memory_limit='5GiB';set preserve_insertion_order=false")
        db.read_parquet(str(spectra)).create_view('historical')
        db.read_parquet(str(master)).create_view('frozen')
        g=db.sql("""with t as (select physical_id,r,nsc_pm_e,nsc_pm_n from frozen
             where spec and mode='joint_two_epoch' and r>=21 and r<23
                 and isfinite(nsc_pm_e+nsc_pm_n))
           select h.q,t.r,t.nsc_pm_e,t.nsc_pm_n from historical h join t on h.external=t.physical_id
           where h.valid and isfinite(h.pm_e+h.pm_n)""").df()
    assert g.q.is_unique and len(g)==156
    print('two-epoch matches',len(g),flush=True)
    root=b/'v2.4/joint'
    old=root/'assessment/qso/private_final_spectral_pairing.parquet'
    extra=b/'v2.6/private_spectra/incremental_three.parquet'
    plan=root/'registration/private_full_coordinate_plan.json'
    receipts=[digest(p) for p in [old,extra,plan]]
    assert receipts==['2e6ef1de7ff80f21aa1d413e766eb4b242028318579cd20aad1e89daf4f223d2',
                      '991f1ec1fa0124676ab2ce9f1bf86bd6abdb34f3c5f0ee933a4f93830a925dd2',
                      '4f97612592cc5a7a74cb545fc78c8ac06fc54c6ab718180af623fabdbbaa75af']
    cols=['ra','dec','nsc_external','nsc_pm_e','nsc_pm_n','nsc_se_e','nsc_se_n']
    # Exactly mode_validation_v26.spectral_parent: old q is the persisted index.
    a=pd.read_parquet(old,columns=cols).rename_axis('q').reset_index()
    c=pd.read_parquet(extra,columns=['q',*cols])
    g=g.merge(pd.concat([a[a.q.isin(g.q)],c[c.q.isin(g.q)]]),on=['q','nsc_pm_e','nsc_pm_n'],validate='one_to_one')
    assert len(g)==156 and g.nsc_external.notna().all() and (g[['nsc_se_e','nsc_se_n']]>0).all().all()
    print('spectral matches',len(g),flush=True)
    a,d=g.ra.to_numpy(),g.dec.to_numpy()
    jobs=[]
    for entry in read_summary(plan)['cores']:
        pick=inside(a,d,entry['spec'],halo=.002)
        if pick.any():jobs.append((entry,g.nsc_external[pick].unique().tolist()))
    assert len(jobs)<=260
    def audit(job):
        entry,ids=job
        p=b/'v2.5/aliases'/entry['core']
        tab=p/'private_nsc_aliases.parquet'
        meta=p/'receipt.json'
        if not tab.is_file() or not meta.is_file():return None,None
        signed=read_summary(meta)
        assert signed['binding']['registration']==entry['source_receipt_sha256'] and digest(tab)==signed['sha256']
        h=pd.read_parquet(tab,columns=['id','pmra','pmdec','pmraerr','pmdecerr','deltamjd','ndet','official_has_finite_pm'],
                          filters=[('id','in',ids)],use_threads=False)
        return h,signed['sha256']
    with ThreadPoolExecutor(3) as pool:parts=list(pool.map(audit,jobs))
    hashes=[h for t,h in parts if h]
    if hashes:
        y=pd.concat([t for t,h in parts if h]).drop_duplicates()
        assert y.id.is_unique and y.official_has_finite_pm.all()
        y.columns=['nsc_external','nsc_pm_e','nsc_pm_n','nsc_se_e','nsc_se_n','deltamjd','ndet','valid']
        g=g.merge(y,how='left',validate='many_to_one')
    else:g['ndet']=g['deltamjd']=np.nan
    return g,dict(receipts=receipts,join=digest(w/'quality_join.json'),inspected=len(jobs),files=len(hashes),
                  aliases=sha256(str(hashes).encode()).hexdigest(),code=digest(Path(__file__)))

def run(b):
    start=time.monotonic()
    w=b/'v2.23'
    dest=w/'quality_nsc_two.json'
    assert not dest.exists()
    g,sig=get_sample(b)
    contents={}
    known=read_summary(w/'quality_qso.json')['data']['comparisons']
    for k in ('21','22'):
        a=stats(g[g.r.between(int(k),int(k)+1,inclusive='left')])
        hist=next(x['raw']['external'] for x in known if x['mag']==k and x['ref']=='nsc' and x['mode']=='joint_two_epoch')
        assert a['n']==hist['n'] and abs(a['pm'][2]-hist['p'][1])<1.e-7
        contents[k]=a
    print('final',contents,round(time.monotonic()-start,2),flush=True)
    save_json(dest,dict(inputs=sig,sample='NSC match of J joint_two_epoch, no re-selection',
                        quantiles=[16,50,68,84],units='mas/yr, days, mas for displacement',data=contents))

if __name__=='__main__':
    assert os.environ.get('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
