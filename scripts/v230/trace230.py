"""Signed, bounded trace of raw opportunities and visit censoring. Slurm, no re-fits."""
import os, json, time, hashlib, argparse
from pathlib import Path
from io import BufferedReader
import multiprocessing as mp
import numpy as np
import pandas as pd
import healpy as hp
import pyarrow.parquet as pq
from scipy.spatial import cKDTree
from astropy.io import fits
from deep_pm.production_targets_v27 import registry,owner_cells,indexed_owner,physical_groups,context
from deep_pm.unified_trial_v27 import CheckedInput,raw_errors
from deep_pm.unified_selection_v27 import native_quality,target_mask,physical_row,photoobj_path
from deep_pm.chromatic_visits_v29 import SDSS
from deep_pm.astrometry import sdss_tai_to_tt
from v228_reverse import S,sky
from test_v228_pairs import sha

assert __debug__ and os.environ.get('SLURM_JOB_ID')
b=Path(os.environ['b'])
a=b/'v2.29/attr'
prior=b/'v2.7/main-production/origins'
dest=Path(os.environ['v'])/'trace'
dest.mkdir(exist_ok=True)
assert sha(Path('trace_design.json'))=='d55dbbe1562683d0d9642121f6c5408e824ac40cf69a4c07636487a68eba7eee'
F=dest/'target.parquet'

def choose(entries,axes):
    if F.exists():
        assert sha(F)==(dest/'target.sha').read_text()
        return pd.read_parquet(F)
    g=pd.read_parquet(a/'classified.parquet',columns=('q ra dec reference_r band tile quad samp first_reason origin xok tok external ground_origin').split())
    assert len(g)==g.q.nunique() and len(g[g.band.eq(22)])==795854
    ra,dec=hp.pix2ang(8,g.tile.values,lonlat=True)
    g['region']=np.where(sky(ra,dec)@np.array([-.867666149,-.198076373,.455983776])<0,'S',np.where(dec>=35,'H','L'))
    g['section']=g.region+'_'+g.samp
    g['kind']=np.where(g.quad=='onlyX',g.first_reason.where(g.first_reason.isin(['SINGLE_NSC','TWO','NO_HIST']),'otherX'),g.quad)
    cells=owner_cells(entries,axes)
    g['core']=[indexed_owner(x,y,cells) for x,y in zip(g.ra,g.dec)]
    g['covered']=g.core.notna()
    g.groupby(['region','samp','band','kind','covered']).size().reset_index(name='N').to_parquet(dest/'frame.parquet')
    old=pd.read_parquet(a/'early.parquet')
    o=old[(old.quad=='onlyX')&(old.first_reason=='SINGLE_NSC')].copy()
    assert len(o)==147 and o.nmeas.sum()==191 and (o.nmeas>0).sum()==140
    prev=o[['q','core','pi1','pi2','w','nmeas']].merge(g.drop(columns='core'),on='q',validate='1:1')
    assert len(prev)==147
    prev['series']='v229'
    rng=np.random.default_rng(230)
    caps=dict(both=6,onlyT=3,none=4,NO_HIST=5,SINGLE_NSC=5,TWO=4,otherX=3)
    sample=[]
    for section,h in g[g.covered].groupby('section'):
        c=sorted(h.core.unique())
        p=rng.choice(c,size=min(10,len(c)),replace=False)
        for (_,band,kind),z in h[h.core.isin(p)].sort_values('q').groupby(['core','band','kind']):
            n=min(len(z),2 if band==23 else caps[kind])
            x=z.iloc[rng.choice(len(z),n,replace=False)].copy()
            x['pi1']=len(p)/len(c); x['pi2']=n/len(z);x['w']=1/(x.pi1*x.pi2)
            sample.append(x)
    t=pd.concat(sample,ignore_index=True)
    t['series']='v230'
    x=pd.concat([prev,t],ignore_index=True)
    x['seen_core']=x.core.isin(old.core); x['seen_q']=x.q.isin(old.q)
    x.to_parquet(F,index=False)
    (dest/'target.sha').write_text(sha(F))
    return x

def pipeline(raw):
    return {k:v for h in raw['stages'].values() if h and h[-1]['state']=='completed' for k,v in h[-1]['outputs'].items()}

def predecessors(core,d):
    marker=json.loads((prior/(core+'.json')).read_bytes())
    rows=[]
    for suffix,cols in [('.parquet',['physical_id','ids','fit_ids','native_flag_words','has_neighbour_competition','mode']),('.ledger.parquet',['ids','reason'])]:
        p=prior/(core+suffix)
        assert sha(p)==marker[p.name]
        rows.append(p)
    ex=set(d.loc[(d.core==d.ground_origin)&d.external.notna(),'external'])
    exact={}
    if ex:
        for x in pd.read_parquet(rows[0],columns=['physical_id','ids','fit_ids','native_flag_words'],filters=[('physical_id','in',list(ex))]).itertuples():
            for k,t in zip(x.ids,x.native_flag_words):
                if k.startswith('SDSS:'):
                    assert k not in exact
                    exact[k]=(x.physical_id,k in x.fit_ids,t)
    return rows,exact

def read_context(d,src,outputs,exact):
    near=[]; anns=[]
    t=cKDTree(sky(d.ra.to_numpy(),d.dec.to_numpy()))
    data=CheckedInput(src/'detections.csv')
    cols=set('survey detection_id exposure_id detector_id ra_deg dec_deg observation_time time_scale time_band_status sigma_east_mas sigma_north_mas band magnitude magnitude_error quality_flags instrument'.split())
    with BufferedReader(data,buffer_size=2**20) as stream:
        for z in pd.read_csv(stream,usecols=lambda c:c in cols,dtype={'exposure_id':str,'detector_id':str},chunksize=120000,low_memory=False):
            valid=np.isfinite(z.ra_deg+z.dec_deg)
            rz=z.loc[valid]
            idx=t.query_ball_tree(cKDTree(sky(rz.ra_deg.to_numpy(),rz.dec_deg.to_numpy())),r=120/S)
            for i,h in enumerate(idx):
                if not h: continue
                u=rz.iloc[h].copy()
                delta=np.linalg.norm(sky(u.ra_deg.values,u.dec_deg.values)-t.data[i],axis=1)*S
                u['q']=d.q.iat[i]
                if min(delta)<.500001:
                    near.append(u[delta<=.5].copy())
                u=u[delta>=3]
                if not len(u): continue
                ok=u.band.eq('r')&u.magnitude.between(12,31)&u.magnitude_error.between(.10857362,.36191207)
                u['depth']=np.where(ok,u.magnitude+2.5*np.log10(.21714724/u.magnitude_error.where(ok)),np.nan)
                anns.append(u[['q','survey','exposure_id','depth']])
            h=z[z.detection_id.isin(exact)].copy()
            if len(h):
                h['q']=h.detection_id.map(lambda k:by_id[exact[k][0]])
                near.append(h)
    assert data.hash.hexdigest()==outputs['detections.csv']
    f=pd.concat(near,ignore_index=True).drop_duplicates(['q','detection_id']).reset_index(drop=True) if near else z.iloc[:0].assign(q=pd.Series(dtype=int))
    cols=['q','survey','exposure_id','depth']
    u=pd.concat(anns,ignore_index=True) if anns else pd.DataFrame(columns=cols)
    ann=u.groupby(cols[:-1],as_index=False).agg(nearby=('q','size'),n_depth=('depth','count'),r5=('depth','median'))
    ann.loc[ann.n_depth<10,'r5']=np.nan
    ann.to_parquet(job/'ann.parquet',index=False)
    if len(f):
        raw_errors(f,src)
        assert not set(exact)-set(f.detection_id)
    return f

def ledger(paths,f):
    fitted=set()
    by=set(f.detection_id)
    rows=[]
    for i,p in enumerate(paths):
        keys=['physical_id','ids','fit_ids','has_neighbour_competition','mode'] if i==0 else ['ids','reason']
        for batch in pq.ParquetFile(p).iter_batches(columns=keys,batch_size=4096,use_threads=False):
            for row in batch.to_pylist():
                if not i:fitted.update(k for k in row['fit_ids'] or [] if k.startswith('SDSS:'))
                for k in by.intersection(row['ids']):
                    rows.append(dict(detection_id=k,linked=not i,historic=row.get('physical_id'),fitted=k in (row.get('fit_ids') or []),
                                  competing=bool(row.get('has_neighbour_competition')),reason=row.get('reason','linked'),mode=row.get('mode')))
    pd.DataFrame(rows,columns=['detection_id','linked','historic','fitted','competing','reason','mode']).to_parquet(job/'matches.parquet',index=False)

    return fitted

def native_early(ids,old_sdss,fitted,src,outputs):
    # Retain both the DPM input and the SAS row. Time is never imputed.
    f=pd.DataFrame([physical_row(k) for k in ids],columns=['run','camcol','field','row'],index=pd.Index(ids,name='detection_id'))
    z=[]; positives=[]
    for (r,c,n),d in f.groupby(['run','camcol','field']):
        file=photoobj_path(SDSS,(r,301,c,n))
        with fits.open(file,memmap=True) as inp:
            tab=inp[1].data
            names={k.upper():k for k in tab.names}
            fetch=lambda k:np.array(tab[names[k]],float)
            ident=pd.Index(fetch('ID').astype(int))
            u=ident.get_indexer(d.row)
            assert (u>=0).all()
            dx,dy,tai=[fetch(k) for k in ['OFFSETRA','OFFSETDEC','TAI']]
            rr=(dx==0)&(dy==0)
            valid=(tai>=4e9)&(tai<=6e9)
            raw=pd.DataFrame(index=d.index)
            raw['flags']=np.array(tab[names['FLAGS']][u,2],np.uint32)
            raw['flags2']=np.array(tab[names['FLAGS2']][u,2],np.uint32)
            raw['offsetra_r']=dx[u,2];raw['offsetdec_r']=dy[u,2]
            for j,k in enumerate('ugriz'):
                raw['ref_'+k]=rr[u,j]
                raw['tai_'+k]=tai[u,j]
            raw['nref']=rr[u].sum(1)
            raw['reference']=np.where(raw.nref==1,np.array(list('ugriz'))[np.argmax(rr[u],axis=1)],np.where(raw.nref==0,'none','multiple'))
            raw['other_unique']=(rr[u]&valid[u]).sum(1)==1
            raw['r_row']=fetch('ROWC')[u,2]
            raw['sn_mag_r']=fetch('PSFMAG')[u,2]
            raw['offset_abs']=np.hypot(dx[u,2],dy[u,2])
            raw['sdss_err_mas']=1.e3*np.hypot(fetch('RAERR')[u],fetch('DECERR')[u])
            raw['run_primary']=(fetch('RESOLVE_STATUS')[u].astype(int)&1)>0
            # Predict without accessing the probe or positive control time in training.
            if not set(old_sdss).isdisjoint(d.index):
                rows=fetch('ROWC')[:,2];mag=fetch('PSFMAG')[:,2]
                pool=rr[:,2]&np.isfinite(rows)&(rows>=-200)&(rows<=1700)
                pool[u]=False
                mask=pool&np.array([f'SDSS:{r}:{c}:{n}:{i}' in fitted for i in ident])
                for i,k in zip(u,d.index):
                    if k not in old_sdss:continue
                    # The SDSS PSF measurement may be censored. Compare on spectral r then.
                    goal=mag[i] if 14<=mag[i]<28 else old_sdss[k]
                    ok=np.flatnonzero(mask&(abs(mag-goal)<=.5))
                    if not len(ok):continue
                    control=ok[np.argmin(abs(mag[ok]-goal))]
                    mask[control]=False
                    train=pool&valid[:,2];train[control]=False
                    if train.sum()<20:continue
                    tau=np.median(tai[train,2])
                    slope,intercept=np.polyfit(rows[train],tai[train,2]-tau,1)
                    pred=tau+intercept+slope*rows
                    residual99=np.quantile(abs(pred[train]-tai[train,2]),.99)
                    passed=(.001<=abs(slope)<=.2) and residual99<=.5 and valid[control,2]
                    truth=tai[control,2]; off=pred[control]-truth
                    nearest=int(np.argmin(np.where(valid[control],abs(pred[control]-tai[control]),np.inf)))
                    positives.append(dict(detection_id=k,paired_id=int(ident[control]),run=r,camcol=c,field=n,passed=passed,
                           err_s=off,wrong_band=nearest!=2,n_peers=int(train.sum()),peer_p99_s=residual99,
                           slope=slope,probe_err_s=pred[i]-tai[i,2],delta_mag=mag[control]-goal))
            z.append(raw)
    pd.DataFrame(positives,columns=['detection_id','paired_id','run','camcol','field','passed','err_s','wrong_band','n_peers','peer_p99_s','slope','probe_err_s','delta_mag']).to_parquet(job/'positive.parquet',index=False)
    if not z:return pd.DataFrame(columns=['flags','flags2'])
    out=f.join(pd.concat(z))
    out['csv_present']=False
    infile=src/'sdss.csv'
    if infile.is_file():
        assert sha(infile)==outputs[infile.name]
        x=pd.read_csv(infile,usecols=lambda k:k.lower() in ['objid','tai_r','offsetra_r','offsetdec_r'],dtype={'objID':str,'objid':str,'OBJID':str})
        x.columns=x.columns.str.lower()
        x.index='SDSS:'+x.objid
        u=x.loc[out.index]
        for k in ['tai_r','offsetra_r','offsetdec_r']:
            np.testing.assert_allclose(u[k].values,out[k].values,rtol=1e-12,atol=1e-7,equal_nan=True)
        out['csv_present']=True
    return out

def process(task):
    global by_id,job
    core,d=task
    job=dest/hashlib.sha256(core.encode()).hexdigest()[:24]
    job.mkdir(exist_ok=True)
    check=job/'proved.json'
    if check.exists():
        if all(sha(job/k)==s for k,s in json.loads(check.read_text()).items()):return
        raise ValueError('Changed completed trace')
    by_id=d.dropna(subset=['external']).set_index('external').q.to_dict()
    e=reg[core];src=Path(e['source'])
    manifest=src/'run_manifest.json'
    assert sha(manifest)==e['source_receipt_sha256']
    receipt=json.loads(manifest.read_bytes())
    outputs=pipeline(receipt)
    paths,exact=predecessors(core,d)
    f=read_context(d,src,outputs,exact)
    old=d[d.series=='v229'].set_index('external').reference_r.to_dict()
    old_sdss={k:old[who] for k,(who,_,_) in exact.items() if who in old}
    fitted=ledger(paths,f)
    ids=list(f[f.survey=='SDSS'].detection_id.unique())
    early=native_early(ids,old_sdss,fitted,src,outputs)
    if len(f):
        f['ok_flag']=native_quality(f,early)
        f['ok_t']=np.isfinite(f.observation_time)&f.time_scale.eq('TT')
        f['ok_err']=np.isfinite(f.sigma_east_mas+f.sigma_north_mas)&f.sigma_east_mas.gt(0)&f.sigma_north_mas.gt(0)
        f['ok_xy']=np.isfinite(f.ra_deg+f.dec_deg)&f.dec_deg.between(-90,90)
        f['ok_net']=physical_groups(f,components)[2]>=0
        f['usable']=target_mask(f,early)&f.time_scale.eq('TT')&f.ok_net
        assert f[['ok_flag','ok_t','ok_xy','ok_err','ok_net']].all(axis=1).eq(f.usable).all()
    if len(early):
        f=f.join(early,on='detection_id')
        sd=f.survey.eq('SDSS')
        e=f[sd]
        ref=e.ref_r.eq(True)
        valid=e.tai_r.between(4e9,6e9)
        if 'time_band_status' in f:
            assert (e.time_band_status.eq('r_reference')==ref).all()
        valid_rows=e[ref&valid]
        # Compare independently reconstructed TT to actual TT when present.
        if len(valid_rows):
            np.testing.assert_allclose(valid_rows.observation_time,sdss_tai_to_tt(valid_rows.tai_r),atol=2.e-9,rtol=0)
        f['first_loss']=np.where(sd,np.select([~np.isfinite(f.tai_r),~f.tai_r.between(4e9,6e9),~f.ref_r.eq(True),~f.ok_t,~f.ok_flag,~(f.ok_err&f.ok_xy),~f.ok_net],
                                               ['no_tai','tai_range','r_unverified','TT','flags','xy_errors','network'],default='passes'),None)
    f['old_exact']=f.detection_id.isin(old_sdss)&f.q.eq(f.detection_id.map({k:by_id[p[0]] for k,p in exact.items()}))
    assert f.old_exact.sum()==len(old_sdss)
    for s in f[f.old_exact].itertuples():
        _,ac,words=exact[s.detection_id]
        assert s.usable==ac and [s.flags,s.flags2]==[int(t,16) for t in words.split(':')[:2]]
    f.to_parquet(job/'visits.parquet',index=False)
    (job/'receipt.json').write_text(json.dumps(dict(core=core,input=sha(manifest),commit=receipt.get('git_commit',receipt.get('commit','unrecorded')),target=sha(F))))
    check.write_text(json.dumps({p.name:sha(p) for p in job.iterdir() if p.is_file()}))

if __name__=='__main__':
    args=argparse.ArgumentParser()
    args.add_argument('--workers',type=int,default=int(os.environ.get('NCPU',5)))
    args.add_argument('--pilot',action='store_true')
    arg=args.parse_args()
    entries,axes=registry(b/'v2.4/joint')
    reg={e['core']:e for e in entries}
    components=context(b)[0]
    d=choose(entries,axes)
    tasks=[(k,g.drop_duplicates('q')) for k,g in d.groupby('core')]
    print('cores',len(tasks),'target',len(d),'old',len(d[d.series=='v229']))
    if arg.pilot: tasks=sorted(tasks,key=lambda v:v[1].nmeas.sum(),reverse=True)[:3]
    t=time.monotonic()
    with mp.get_context('fork').Pool(arg.workers) as pool:
        for i,_ in enumerate(pool.imap_unordered(process,tasks)):
            if (i+1)%5==0 or i+1==len(tasks):print('cores',i+1,round(time.monotonic()-t,1),flush=True)
