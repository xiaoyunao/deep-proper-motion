"""Wide historical DR3 controls. Compute on NERSC, strict read-only release.

From the signed v2.27 runtime dir with PYTHONPATH=src:
    python -Bu v228_gaia.py --out "$PSCRATCH/deep-proper-motion/v2.28/gaia" --workers 7
    python -Bu v228_gaia.py --out "$PSCRATCH/deep-proper-motion/v2.28/gaia" --verify

Only gaia.json may be shared. The role history is not independent new sky.
"""
import argparse
import gc
import hashlib
import json
import os
from multiprocessing import get_context
from pathlib import Path
import time

for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[k]="1"

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from scipy.spatial import cKDTree
from deep_pm.catalogue_v227 import Catalogue, group, transport
from deep_pm.catalogue_v226 import sha
from deep_pm.coordinate_metric import sky_basis, fit_vector_motion
from deep_pm.astrometry import project, MAS_PER_RADIAN
from deep_pm.standard_motion import icrs_motion
from deep_pm.metrics_v226 import stat

BASE=Path(os.getenv("PSCRATCH","."))/"deep-proper-motion"
PIN="2ff18ee3bab1cd3da56ba26ff2d546a1869c5ac5bed87e5dc3c867b1ca1ecffa"
SETS=["v2.15/expanded","v2.16/new","v2.17/fresh","v2.18/extra","v2.19/extra"]
FIELDS=["RA","DEC","PARALLAX","PMRA","PMDEC"]
SIG=[s+"_ERROR" for s in FIELDS]
COR=[(i,j,FIELDS[i]+"_"+FIELDS[j]+"_CORR") for i in range(5) for j in range(i+1,5)]
REF=FIELDS+SIG+["REF_EPOCH"]+[k for i,j,k in COR]
KEY="physical_id"
GP=["G"+str(i) for i in range(10)]
FORK=get_context("fork")
COLS=("physical_id ra_deg dec_deg ra dec E N pmra pmdec pm_e pm_n cov response component "
      "member_sha spec competition reference_used holdout_reference runs nights origin baseline "
      "nfit status passes r key_id pointlike run obs_gi").split()
SEED=228314


def log(*v):
    print(round(time.monotonic(),1),*v,flush=True)


def clean(x):
    if isinstance(x,dict):return {str(k):clean(v) for k,v in x.items()}
    if isinstance(x,np.ndarray):return clean(x.tolist())
    if isinstance(x,np.generic):return clean(x.item())
    if isinstance(x,(tuple,list)):return [clean(v) for v in x]
    if isinstance(x,float) and not np.isfinite(x):return None
    return x


def save(path,obj):
    with path.open("x") as f:
        json.dump(clean(obj),f,sort_keys=True,indent=2,allow_nan=False)
        f.write("\n")


def init():
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)


def load(stage):
    """These are the historical DR3 test roles. Do not reuse anchors or training stars."""
    root=BASE/stage
    p,q=root/"private_join.parquet",root/"private_truth.parquet"
    receipt=dict(visits=sha(p),gaia=sha(q))
    cols=[KEY,"detection_id","origin","gid","r","observation_time","mode","zone","dxe","dxn",*GP]
    f=pd.read_parquet(p,columns=cols,filters=[("sample","=","test")],use_threads=False)
    receipt.update(old_test=f[KEY].nunique(),origins=f.origin.nunique())
    f=f[f["mode"].eq("joint_multi_epoch")&f.zone.eq(3)&f.r.gt(15)&f.r.lt(21)].copy()
    t=pd.read_parquet(q,use_threads=False)
    t.index=t.index.astype(str)
    g=t[(t.DUPLICATED_SOURCE==0)&(t.NON_SINGLE_STAR==0)&(t.IPD_FRAC_MULTI_PEAK<=2)&
          (t.RUWE<1.4)&(t.VISIBILITY_PERIODS_USED>=9)&(t.PARALLAX.abs()<15)&
          (np.hypot(t.PMRA,t.PMDEC)<500)&(t.ASTROMETRIC_EXCESS_NOISE_SIG<5)]
    f["gid"]=f.gid.astype(str)
    assert t.index.is_unique and f.gid.isin(g.index).all()
    # Match stellar_phot_v213.key('dr213:'+gid) exactly.
    assert all(int(hashlib.sha256(("v29:dr213:"+i).encode()).hexdigest(),16)%10>=8
               for i in f.gid.unique())
    f["mesh"]=stage.split("/")[0]
    r=f.drop_duplicates(KEY)[[KEY,"gid","mesh"]].join(g[REF+["RUWE","VISIBILITY_PERIODS_USED"]],on="gid")
    assert np.isfinite(r[REF].to_numpy(float)).all() and (r[SIG].values>0).all()
    receipt.update(eligible=len(r),eligible_visits=len(f))
    visits=f[[KEY,"detection_id","observation_time","dxe","dxn",*GP]]
    log("roster",stage,len(r),len(visits))
    return r,visits,receipt


def select(n):
    with FORK.Pool(min(n,3),initializer=init) as pool:
        items=pool.map(load,SETS)
    ids=pd.concat([s[0] for s in items],ignore_index=True)
    v=pd.concat([s[1] for s in items],ignore_index=True)
    meta=dict(cache=dict(zip(SETS,[s[2] for s in items])),eligible=len(ids))
    # Reject all aliases. No conditioning on measured PM.
    duplicates=ids[KEY].duplicated(False)|ids.gid.duplicated(False)
    ids=ids.loc[~duplicates].set_index(KEY,verify_integrity=True)
    v=v[v[KEY].isin(ids.index)].set_index("detection_id",verify_integrity=True)
    meta.update(unique=len(ids),ambiguous=duplicates.sum(),member_rows=len(v))
    return ids,v,meta


def read_subset(path,ids,cols=None):
    p=pq.ParquetFile(path)
    ix=pa.array(ids,type=p.schema_arrow.field(KEY).type)
    items=[]
    for b in p.iter_batches(columns=cols,use_threads=False,batch_size=32768):
        good=pc.is_in(b.column(KEY),value_set=ix)
        if pc.any(good).as_py():items.append(b.filter(good).to_pandas(use_threads=False))
    return pd.concat(items,ignore_index=True) if items else pd.DataFrame()


def extract(k):
    """Only indexed partitions. Verify signed ground and visit files before sampling."""
    from deep_pm.wideaudit_v227 import verified
    rec=CAT.records[k]
    path=CAT.bound(k)
    t=read_subset(path,IDS,COLS)
    if not len(t):return None
    np.testing.assert_array_equal(t[["pmra","pmdec"]],t[["E","N"]])
    inp=json.loads(verified(path.parent/"read.json",rec["input"]).read_text())
    visit=verified(path.parent/"visits.parquet",inp["panel"])
    v=read_subset(visit,t[KEY].tolist())
    assert len(v)==int(t.nfit.sum()) and v.detection_id.is_unique
    stamps=v.groupby(KEY,sort=False).detection_id.apply(lambda s:hashlib.sha256("\n".join(s).encode()).hexdigest())
    np.testing.assert_array_equal(t.member_sha,stamps.reindex(t[KEY]))
    t["partition"]=k
    v["audit_batch"]=k.split("-")[0]
    return t,v,(rec["sha256"],inp["panel"])


def bind(gaia,prior,n,meta):
    global CAT,IDS
    from deep_pm.lookup_v227 import select as locations
    from deep_pm import wideaudit_v227 as review
    CAT=review.CAT=Catalogue(BASE/"v2.27/release.json")
    assert CAT.signature==PIN
    IDS=gaia.index.tolist()
    parts=locations(CAT.root,CAT.meta["lookup"],IDS,None)
    log("indexed partitions",len(parts),len(IDS))
    stamps=[]
    with FORK.Pool(n,initializer=init,maxtasksperchild=18) as pool:
        ordered=sorted(parts,key=lambda k:-CAT.records[k]["visits"])
        for x in pool.imap_unordered(extract,ordered):
            if x is not None:stamps.append(x)
            if len(stamps)%60==0:log("partitions read",len(stamps))
    v=pd.concat([x[1] for x in stamps],ignore_index=True)
    g=pd.concat([x[0] for x in stamps],ignore_index=True).set_index(KEY,verify_integrity=True)
    meta.update(ground=len(g),partitions=len(stamps),members=len(v),missing=len(gaia)-len(g),
        signature=hashlib.sha256(json.dumps(sorted(x[2] for x in stamps)).encode()).hexdigest())
    del stamps
    g=g.join(gaia,validate="one_to_one")
    assert g.gid.is_unique and g.r.lt(21).all() and v.detection_id.is_unique
    # Require agreement of every visit including its physical source, time and cardinality.
    p=prior.reindex(v.detection_id)
    old_counts=prior.groupby(KEY).size()
    same=p[KEY].to_numpy()==v[KEY].values
    same &= np.isclose(p.observation_time,v.observation_time,atol=1e-8,rtol=0)
    agree=g.nfit.eq(old_counts.reindex(g.index)) & pd.Series(same,index=v[KEY]).groupby(level=0).all().reindex(g.index)
    meta["date_or_members_changed"]=int((~agree).sum())
    q=~g.spec & ~g.reference_used & ~g.competition & ~g.holdout_reference
    meta.update(reference=g.reference_used.sum(),competing=g.competition.sum(),spectroscopic=g.spec.sum(),
                legacy_motion=g.key_id.lt(0).sum(),clean_same=(q&agree).sum())
    g=g[agree&q].sort_index()
    v=v[v[KEY].isin(g.index)].copy().reset_index(drop=True)
    assert v.time_scale.eq("TT").all()
    assert len(v)==g.nfit.sum() and v[KEY].nunique()==v[KEY].ne(v[KEY].shift()).sum()
    assert not v.component.ne(v[KEY].map(g.component)).any()
    meta.update(clean_visits=len(v),clean_origins=g.origin.nunique())
    used=set(v.audit_batch)
    review.BATCH={k:d for k,d in review._batch_map(CAT).items() if k in used}
    return g,v


def apparent(t,src):
    """TT MJD -> Gaia's first-order geocentric apparent direction and full whitened 5D factor."""
    from astropy.coordinates import get_body_barycentric
    from astropy.time import Time
    from deep_pm.astrometry import years
    t=np.asarray(t,float)
    u,i=np.unique(t,return_inverse=True)
    au=get_body_barycentric("earth",Time(u,scale="tt",format="mjd")).xyz.to_value("au").T[i.ravel()]
    base=sky_basis(src.RA,src.DEC)
    p=np.zeros((len(src),2,5))
    p[:,0,0]=p[:,1,1]=1.
    p[:,0,3]=p[:,1,4]=years(t)-src.REF_EPOCH.to_numpy()
    p[:,:,2]=-np.einsum("nij,nj->ni",base[:,1:],au)
    rho=np.tile(np.eye(5),(len(src),1,1))
    for e,n,c in COR:rho[:,e,n]=rho[:,n,e]=src[c].to_numpy()
    chol=src[SIG].to_numpy()[:,:,None]*np.linalg.cholesky(rho)
    delta=(p[:,:,2:]@src[FIELDS[2:]].to_numpy()[:,:,None])[...,0]
    unit=base[:,0]+np.einsum("nij,ni->nj",base[:,1:],delta)/MAS_PER_RADIAN
    unit/=np.linalg.norm(unit,axis=1)[:,None]
    return unit,p@chol


def sphere(x):
    return np.degrees(np.arctan2(x[:,1],x[:,0]))%360,np.degrees(np.arctan2(x[:,2],np.hypot(x[:,0],x[:,1])))


def calculate(bounds):
    from deep_pm import replay_v226 as r
    a,b=bounds
    v=VISITS.iloc[a:b].reset_index(drop=True)
    g=CATALOGUE.loc[v[KEY].to_numpy()]
    ref=PRIOR.loc[v.detection_id]
    center,jp,(tp,t,c,j,*_),*_=r.panels(v,False)
    unit,factor=apparent(v.observation_time.to_numpy(),g)
    xy=project(*sphere(unit),center)
    truth=ref[["dxe","dxn"]].to_numpy()
    old=ref[GP].to_numpy().reshape(-1,2,5)
    pdiff=float(abs(truth-xy).max())
    cdiff=float(abs(old-factor).max())
    np.testing.assert_allclose(truth,xy,rtol=0,atol=1.e-4)
    np.testing.assert_allclose(old,factor,rtol=1.e-7,atol=1.e-6)
    prior=j@factor
    ids=v[KEY].to_numpy()
    edges=np.r_[0,np.flatnonzero(ids[1:]!=ids[:-1])+1,len(v)]
    rows=[]
    for start,end in zip(edges[:-1],edges[1:]):
        s=slice(start,end)
        row=[ids[start]]
        for data in [tp,jp]:
            fit=fit_vector_motion(data[s],t[s],c[s],2015.5)
            pm=icrs_motion(*fit.coeff,center)["pm_icrs_masyr"]
            # Propagate the *same* random Gaia state through all epochs of a given source.
            frozen=fit_vector_motion(xy[s],t[s],c[s],2015.5,frozen_weight=fit.weight)
            ext=icrs_motion(*frozen.coeff,center)
            h=np.einsum("ij,jna->ina",ext["state_jacobian"][[1,3]],frozen.influence)
            d=np.einsum("pni,nij->pj",h,prior[s])
            row.extend([*pm,*ext["pm_icrs_masyr"],(d@d.T).ravel()])
        rows.append(row)
    return rows,pdiff,cdiff


def project_gaia(g,v,prior,n,meta):
    from deep_pm import wideaudit_v227 as review
    from deep_pm.produce_v227 import r,grid
    global VISITS,PRIOR,CATALOGUE
    r.base()
    meta["knots"]=review._networks(v,n,r,grid)
    log("replay visit operators",len(v))
    VISITS=v.sort_values(["component",KEY],kind="stable",ignore_index=True)
    PRIOR=prior
    CATALOGUE=g
    tasks=[]
    for ix in VISITS.groupby("component",sort=True).indices.values():
        idx=VISITS.iloc[ix]
        start=idx.index[~idx[KEY].duplicated()].values
        edges=np.r_[start[np.r_[True,np.diff(start//2500+np.arange(len(start))//100)>0]],ix[-1]+1]
        tasks.extend(zip(edges[:-1],edges[1:]))
    assert sum(b-a for a,b in tasks)==len(v)
    out=[]
    with FORK.Pool(n,initializer=init) as pool:
        for s in pool.imap_unordered(calculate,tasks):out.append(s)
    meta.update(epoch_mas_max=max(i[1] for i in out),factor_mas_max=max(i[2] for i in out))
    rows=[x for o in out for x in o[0]]
    loc=pd.DataFrame(rows,columns=[KEY,*"te tn TgE TgN Tg je jn JgE JgN Jg".split()]).set_index(KEY,verify_integrity=True)
    assert len(loc)==len(g)
    q=g.join(loc)
    pm=q[["E","N","pm_e","pm_n"]].to_numpy()
    rec=q[["te","tn","je","jn"]].to_numpy()
    meta["pm_max_abs_diff"]=np.abs(pm-rec).max(axis=0)
    np.testing.assert_allclose(pm,rec,rtol=1e-7,atol=1e-6)
    del VISITS,PRIOR,CATALOGUE
    return q.reset_index()

def xrecords(path,g,meta):
    """One bounded-window scan of V3. Retain only local neighbours of roster stars."""
    from astropy.io import fits
    def old_epochs(stamp):
        from astropy.time import Time
        stamp=np.asarray(stamp,float)
        yr=np.where((stamp>=2000)&(stamp<=2040),stamp,np.nan)
        t=np.where(stamp>2400000,stamp-2400000.5,stamp)
        day=(t>=53000)&(t<=65000)
        if day.any():yr[day]=Time(t[day],format="mjd",scale="utc").tt.jyear
        return yr
    gt=sky_basis(g.RA,g.DEC)[:,0]
    lookup=cKDTree(gt)
    tile=np.zeros((3600,7200),bool)
    # A 30'' radius around each Gaia epoch covers |mu| <500, the 10'' shift and isolation.
    for w in range(-1,2):
        for k in range(-2,3):
            tile[np.clip(np.floor((g.DEC+90)*20).astype(int)+w,0,3599),
                 (np.floor(g.RA*20).astype(int)+k)%7200]=1
    st=path.stat()
    assert st.st_size==46955050560 and g.DEC.abs().max()<84.
    views=[]
    n=268314513
    rows=gaia=hits=valid=0
    import collections
    labels=collections.Counter()
    width=3_000_000
    for start in range(0,n,width):
        with fits.open(path,memmap=True,character_as_bytes=True) as hd:
            assert len(hd[1].data)==n
            h=hd[1].data[start:start+width]
            a=np.asarray(h["RA"],float);d=np.asarray(h["DEC"],float)
            good=np.isfinite(a+d)&(abs(d)<=90)
            ii=np.flatnonzero(good)
            ii=ii[tile[np.clip(np.floor((d[ii]+90)*20).astype(int),0,3599),
                       np.floor((a[ii]%360)*20).astype(int)%7200]]
            if len(ii):
                near=lookup.query(sky_basis(a[ii],d[ii])[:,0],distance_upper_bound=30000/MAS_PER_RADIAN)[0]
                ii=ii[np.isfinite(near)]
            rows+=len(ii)
            full=np.char.strip(h["PM_SOURCE"].astype("U10"))
            desi=full=="DESI"
            labels["DESI"]+=int(desi.sum())
            extra,ns=np.unique(full[~desi],return_counts=True)
            for name,count in zip(extra,ns):labels[str(name)]+=int(count)
            key=full[ii]
            gaia+=np.char.startswith(np.char.upper(key),"GAIA").sum()
            ii=ii[key=="DESI"]
            hits+=len(ii)
            if len(ii):
                tx=old_epochs(h["MJD_DESI"][ii])
                ts=2000.+(np.asarray(h["MJD_SDSS"][ii],float)-51544.5)/365.25
                p=np.c_[h["PMRA"][ii],h["PMDEC"][ii]].astype(float)
                e=np.c_[h["PMRA_ERR"][ii],h["PMDEC_ERR"][ii]].astype(float)
                ok=(np.isfinite(tx+ts)&(tx>ts)&(np.abs(p)<1.e5).all(1)&np.isfinite(e).all(1)&(e>0).all(1))
                valid+=int(ok.sum())
                if ok.any():
                    use=ii[ok]
                    views.append(pd.DataFrame(dict(xrow=use+start,xra=a[use],xdec=d[use],ts=ts[ok],
                        tx=tx[ok],xE=p[ok,0],xN=p[ok,1],xe=e[ok,0],xn=e[ok,1])))
            del h,a,d
        if start%(width*16)==0:
            gc.collect()
            log("Xiao local valid",min(n,start+width),valid)
    assert (path.stat().st_size,path.stat().st_mtime_ns)==(st.st_size,st.st_mtime_ns)
    meta["all_PM_SOURCE"]=dict(labels)
    meta.update(fits_bytes=st.st_size,V3=n,within30=rows,gaia_omitted=gaia,ground=hits,valid=valid)
    assert len(views)>0
    return pd.concat(views,ignore_index=True)


def pair(g,x,info):
    """Reciprocal isolated match at the Xiao late epoch using Gaia, independent of T/J/X PMs."""
    def coords_at(ra,dec,pm,dt):
        basis=sky_basis(ra,dec)
        v=basis[:,0]+np.einsum("nij,ni->nj",basis[:,1:],pm)*np.asarray(dt)[:,None]/MAS_PER_RADIAN
        return v/np.linalg.norm(v,axis=1)[:,None]
    from astropy.time import Time
    def mjd(a):
        return Time(np.asarray(a,float),format="jyear",scale="tt").mjd
    ga=sky_basis(g.RA,g.DEC)[:,0]
    late=sky_basis(x.xra,x.xdec)[:,0]
    # Pairwise exact DR3 propagation for any relevant competing neighbour, including for the offset control.
    near=cKDTree(ga).sparse_distance_matrix(cKDTree(late),30000/MAS_PER_RADIAN,output_type="coo_matrix")
    i,j=near.row,near.col
    u,_=apparent(mjd(x.tx.iloc[j]),g.iloc[i])
    def both(dist,radius,margin):
        ab,ba=np.full(len(g),np.inf),np.full(len(x),np.inf)
        np.minimum.at(ab,i,dist)
        np.minimum.at(ba,j,dist)
        win=(dist==ab[i])&(dist==ba[j])
        ok=(dist<=radius)&win
        ng,nx=np.zeros(len(g),int),np.zeros(len(x),int)
        np.add.at(ng,i,dist<=ab[i]+margin)
        np.add.at(nx,j,dist<=ba[j]+margin)
        return ok&(ng[i]==1)&(nx[j]==1)
    d=np.linalg.norm(u-late[j],axis=1)*MAS_PER_RADIAN
    use=both(d,1000,300)
    control=sky_basis(*sphere(u))[:,1]*10000/MAS_PER_RADIAN
    dist=np.linalg.norm(u+control-late[j],axis=1)*MAS_PER_RADIAN
    alt=coords_at(x.xra,x.xdec,x[["xE","xN"]].values,2015.5-x.tx)
    pos=sky_basis(g.ra_deg,g.dec_deg)[:,0]
    measured=both(np.linalg.norm(pos[i]-alt[j],axis=1)*MAS_PER_RADIAN,1000,300)
    info.update(pairs=len(i),accepted=use.sum(),unmatched=len(g)-use.sum(),tight=(d[use]<=500).sum(),
                control10=both(dist,1000,300).sum(),j2015_with_xpm=measured.sum(),
                same_x_under_xpm=(measured&use).sum(),median_distance_mas=np.median(d[use]) if use.any() else None)
    h=x.iloc[j[use]].copy().reset_index(drop=True)
    h[KEY]=g[KEY].to_numpy()[i[use]]
    h["sep"]=d[use]
    assert h[KEY].is_unique and h.xrow.is_unique
    if len(h):
        q=g.iloc[i[use]]
        span=(h.tx-h.ts).to_numpy()
        early,F=apparent(mjd(h.ts),q)
        late,G=apparent(mjd(h.tx),q)
        # Linearized at the DR3 catalogue basis. Epochs are effective SDSS and LS epochs.
        pm=np.einsum("nij,nj->ni",sky_basis(q.RA,q.DEC)[:,1:],late-early)*MAS_PER_RADIAN/span[:,None]
        Q=(G-F)/span[:,None,None]
        h["Xg"]=list((Q@Q.transpose(0,2,1)).reshape(-1,4))
        h["XgE"],h["XgN"]=pm.T
    else:
        h["Xg"],h["XgE"],h["XgN"]=None,np.nan,np.nan
    return g.merge(h,on=KEY,how="left",validate="1:1")


def residual(a):
    return {k:a[cols].to_numpy(float)-a[[k+"gE",k+"gN"]].to_numpy(float)
            for k,cols in (("X",["xE","xN"]),("J",["pm_e","pm_n"]),("T",["E","N"]))}


def paired(a):
    """Pointwise bootstraps on identical sampled RING8 blocks. Coverage conditional on frame."""
    from deep_pm.metrics_v226 import bootquant
    out=dict(n=len(a))
    if len(a)<10:return out
    common=a.xrow.notna().all()
    blocks,labels=pd.factorize(a.cell)
    counts=np.bincount(blocks)
    out.update(origins=a.origin.nunique(),nets=a.component.nunique(),scan_labels=a.run.nunique(),
               single=a.runs.eq(1).sum(),multi=a.runs.gt(1).sum(),r_median=a.r.median(),
               baseline=a.baseline.median(),nights=a.nights.median(),runs=a.runs.median(),
               blocks=len(labels),effective_blocks=counts.sum()**2/(counts@counts),peak=counts.max()/counts.sum())
    dist=residual(a)
    names=["X","J","T"] if common else ["J","T"]
    ev={}
    for k in names:
        external=np.stack(a[k+"g"].values).reshape(-1,2,2)
        if k=="T":
            cov=np.stack(a["cov"]).reshape(-1,4,4)[:,1::2,1::2]+external
        elif k=="X":
            cov=external+np.eye(2)[None]*a[["xe","xn"]].values[:,None,:]**2
        else:cov=None
        item=stat(dist[k],cov)
        item["std"]=dist[k].std(axis=0,ddof=1)
        item["gaia_sigma"]=np.sqrt(external.diagonal(axis1=1,axis2=2)).mean(axis=0)
        difference=a[[k+"gE",k+"gN"]].values-a[["PMRA","PMDEC"]].values
        item["parallax_effect_p68"]=np.percentile(np.linalg.norm(difference,axis=1),68)
        item["direct"]=stat(dist[k]+difference)
        out[k]=item
        ev[k]=np.linalg.norm(dist[k],axis=1)
    out["J_minus_T"]=out["J"]["p68"]-out["T"]["p68"]
    if common:
        out["X_minus_J"]=out["X"]["p68"]-out["J"]["p68"]
        out["X_minus_T"]=out["X"]["p68"]-out["T"]["p68"]
        out["gain_pct"]=100*out["X_minus_T"]/out["X"]["p68"]
        out["X_gt20_T_le20"]=int(((ev["X"]>20)&(ev["T"]<=20)).sum())
        out["X_le20_T_gt20"]=int(((ev["X"]<=20)&(ev["T"]>20)).sum())
    if len(labels)<2:return out
    draws=1200
    rng=np.random.default_rng(SEED)
    bag=rng.multinomial(len(labels),np.full(len(labels),1./len(labels)),draws)
    p={k:bootquant(ev[k],blocks,bag,p=.68) for k in names}
    intervals={k+"_p68":np.percentile(p[k],[2.5,97.5]) for k in names}
    if common:
        intervals.update(X_minus_T=np.percentile(p["X"]-p["T"],[2.5,97.5]),
                         gain_pct=np.percentile(100*(1-p["T"]/p["X"]),[2.5,97.5]))
    for k in names:
        boot=[bootquant(dist[k][:,axis],blocks,bag) for axis in [0,1]]
        intervals[k+"_EN"]=np.percentile(boot,[2.5,97.5],axis=1)
    out["bootstrap95"]=intervals
    return out


def fields(g):
    count=[]
    for ix in g.groupby(["origin","component"],sort=True).indices.values():
        if len(ix)<10:continue
        a=g.iloc[ix].copy()
        center=sphere(sky_basis(a.ra,a.dec)[:,0].mean(0,keepdims=True))
        center=tuple(float(x[0]) for x in center)
        z=transport(a.ra,a.dec,center)
        w=np.full(len(a),1./len(a))
        ext=z@np.stack(a.Tg).reshape(-1,2,2)@z.transpose(0,2,1)
        ops=group(a,w,center)
        truth=np.einsum("n,nij,nj->i",w,z,a[["TgE","TgN"]].values)
        V=(ext*w[:,None,None]**2).sum(0)
        mean=ops["motion"]-truth
        count.append((mean,ops["independent"],ops["shared"],V,ops["full"]+V,len(a)))
    if len(count)<5:return dict(fields=len(count))
    u,ind,shared,gaia,full,n=[np.asarray(v) for v in zip(*count)]
    sig=lambda t:np.median(np.sqrt(np.diagonal(t,axis1=1,axis2=2)),axis=0)
    return dict(fields=len(n),n=n.sum(),field_size=np.quantile(n,[.1,.5,.9]),rms=np.sqrt((u*u).sum(1).mean()),
                average_EN=u.mean(0),raw=stat(u,full),median_se_E_N=dict(independent=sig(ind),
                common48=sig(shared),external5=sig(gaia),combined=sig(full)))


def evaluate(g):
    primary=g.xrow.notna()
    result={}
    for key,eligible in [("all",np.ones(len(g),bool)),("X_match",primary),("X_tight",g.sep.le(500)),
                        ("X_single",primary&g.runs.eq(1)),("X_multi",primary&g.runs.gt(1)),
                        ("X_only_B",primary&g.passes.eq(127)),("X_nonB",primary&g.passes.ne(127)),
                        ("X_complete_support",primary&g.status.eq("processed")),
                        ("X_partial_or_none",primary&g.status.ne("processed")),
                        ("X_r_lt18",primary&g.r.lt(18)),("X_r_ge18",primary&g.r.ge(18)),
                        ("not_X",~primary)]:
        result[key]=paired(g[eligible])
    return dict(sample=result,field_T=fields(g),field_common_T=fields(g[primary]))

def main(args):
    import healpy as hp
    from astropy.utils import iers
    iers.conf.auto_download=False
    init()
    out=args.out
    assert __debug__ and os.getenv("SLURM_JOB_ID")
    os.umask(0o077)
    out.mkdir(parents=True,exist_ok=True)
    private=out/"private_gaia.parquet"
    ticket=out/"private_gaia.json"
    report=out/"gaia.json"
    start=time.monotonic()
    if ticket.is_file():
        record=json.loads(ticket.read_text())
        assert record["release"]==Catalogue(BASE/"v2.27/release.json").signature==PIN
        assert record["private_hash"]==sha(private)
        g=pd.read_parquet(private)
        meta=record["inputs"]
        log("resume",len(g))
    else:
        assert not args.verify
        ids,prior,meta=select(args.workers)
        g,v=bind(ids,prior,args.workers,meta)
        log("signed stars",len(g),len(v),g.origin.nunique(),g[["RA","DEC"]].shape)
        g=project_gaia(g,v,prior,args.workers,meta)
        del ids,prior,v
        gc.collect()
        log("matched Gaia state",len(g),meta["pm_max_abs_diff"])
        g["cell"]=hp.ang2pix(8,g.ra_deg.values,g.dec_deg.values,lonlat=True)
        meta["Xiao"]={}
        x=xrecords(args.xiao,g,meta["Xiao"])
        g=pair(g,x,meta["Xiao"])
        log("Xiao",meta["Xiao"])
        tmp=private.with_suffix(".partial")
        g.to_parquet(tmp,index=False,compression="zstd")
        assert not private.exists()
        tmp.rename(private)
        record=dict(release=PIN,private_hash=sha(private),inputs=meta,generation=sha(__file__))
        save(ticket,record)
    assert g[KEY].is_unique and g.gid.is_unique and g.r.lt(21).all()
    assert g.xrow.dropna().is_unique
    a=g[g.xrow.notna()]
    obs=evaluate(g)
    if len(a)>=10:
        for k,d in residual(a).items():
            r=np.hypot(d[:,0],d[:,1])
            q=obs["sample"]["X_match"][k]
            np.testing.assert_allclose([q["p68"],q["p95"]],np.quantile(r,[.68,.95]))
            assert q["count20"]==sum(r>20)
        assert len(a)==meta["Xiao"]["accepted"]
    payload=dict(release=PIN,inputs=meta,generation=record["generation"],scoring=sha(__file__),
      scope="v2.15-19 archived Gaia DR3 test identities, high quality, 15<r<21, same ground visits. Historical control, not a census.",
      selection="DR3 propagated to external effective epoch, reciprocal <=1 arcsec, gaps >0.3 arcsec within tested roster. DESI ground rows only.",
      propagation="TT ground time, geocentric first-order five parameters, common state across visits. J and T ground weights separate. X uses binary effective epochs.",
      conditional="T repeat includes shared 48 draws, Gaia treated independently between stars. No reference-frame independence from Gaia assumed. X errors diagonal only.",
      seed=SEED,draws=1200,blocks="RING8 J2015.5 parent",units="mas/yr",**obs)
    if args.verify:
        prior=json.loads(report.read_text())
        assert prior==clean(payload)
        log("independent process reproduced",len(g),len(a),sha(report))
    else:
        save(report,payload)
        log("complete",len(g),len(a),round(time.monotonic()-start,2))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--xiao",type=Path,default=BASE.parent/"proper_motion/desipm.fits")
    ap.add_argument("--workers",type=int,default=7,choices=range(1,13))
    ap.add_argument("--verify",action="store_true")
    main(ap.parse_args())

