"""Private v2.28 bounded replay on a compute node, old inputs always read-only.
Only aggregate replay.json is eligible for publication. Failure tracebacks
stay in the private destination. CPU invocation from the v2.28 scripts dir:
  python -Bu v228_replay.py --out "$v/replay" --workers 4
PYTHONPATH must expose the v2.27 signed runtime and its historical dependencies.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import resource
import time
import traceback

for var in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

RELEASE = "2ff18ee3bab1cd3da56ba26ff2d546a1869c5ac5bed87e5dc3c867b1ca1ecffa"
# Fixed from published v227_audit before new outcomes. Four components,
# partial/no coverage, RA seam, amended records, and edges. No cut on motion.
KEYS = ("W0156-11","W0152-8","W0059-11","W0230-1","W0231-0","W0232-0","W0123-10","W0140-7")
SEED = "replay228/"


def choose(a):
    from deep_pm.catalogue_v227 import candidates
    a = a.copy()
    a["rank"] = [hashlib.sha256((SEED+str(x)).encode()).digest()[:8] for x in a.physical_id]
    a = a.sort_values("rank",kind="stable")
    a["role"] = np.where(a.spec,"spec",np.where(candidates(a),"candidate","other"))
    a["mag"] = np.select([a.r.lt(21),a.r.lt(22),a.r.lt(23),a.r.ge(23)],[0,1,2,3],default=4)
    z = a.groupby(["role","mag",a.runs.gt(1)],sort=False).head(5)
    z = [z]+[a[mask].head(6) for mask in [a.key_id.lt(0),a.competition,a.edge,a.reference_used,
        a.holdout_reference,a.held,a.obs_gi.isna(),a.status.ne("processed"),(a.ra>=355)|(a.ra<5)]]
    return pd.concat(z,ignore_index=True).drop_duplicates("physical_id")


def load_one(cat,key,a):
    from deep_pm.io import read_summary
    p = cat.records[key]
    path = cat.bound(key)
    rec = read_summary(a.verified(path.parent/"read.json",p["input"]))
    tab = pq.ParquetFile(path).read(columns=a.COLS+["ra"],use_threads=False).to_pandas(use_threads=False)
    assert tab.physical_id.is_unique and len(tab)==p["n"]
    z = choose(tab)
    ids = set(z.physical_id)
    g,t,_ = a._ground(path,ids,p,a.BATCH[key.split("-")[0]].get("component",0))
    vis = a.verified(path.parent/"visits.parquet",rec["panel"])
    v,_,_,_ = a._visits(vis,ids,t,p)
    assert v.detection_id.is_unique and set(v.physical_id)==ids
    assert v.physical_id.nunique()==v.physical_id.ne(v.physical_id.shift()).sum()
    sig = v.groupby("physical_id",sort=False).detection_id.apply(
        lambda x:hashlib.sha256("\n".join(x).encode()).hexdigest())
    np.testing.assert_array_equal(g.member_sha,sig.reindex(g.physical_id))
    extra = ["role","competition","reference_used","held","holdout_reference","spec","pointlike"]
    g = g.merge(z[["physical_id"]+extra],on="physical_id",validate="one_to_one")
    v["audit_batch"] = key.split("-")[0]
    return g,v,dict(partition=key,sha256=p["sha256"],visits_sha256=rec["panel"],
        all_rows=len(tab),all_visits=p["visits"],n=len(g),visits=len(v))


def independent(x,t,c,j,net,p,early,sig,law,kind,center):
    """W0 whitened QR/lstsq, independent of normal-equation fit_vector_motion.
    Repeat measurement noise and floor in native units. Sum 48 aligned draws
    BEFORE centering; variance of their sum retains all cross terms.
    """
    from deep_pm.standard_motion import icrs_motion
    n = len(t)
    X = np.zeros((n,2,4))
    X[:,0,0], X[:,1,2] = 1., 1.
    X[:,0,1] = X[:,1,3] = t-np.mean(t)
    center_xy = np.median(x,axis=0)
    xy = x-center_xy
    chol_inv = np.linalg.inv(np.linalg.cholesky(c))
    w = np.ones(n)
    steps = 8 if n>=3 else 1
    for step in range(steps):
        L = chol_inv*np.sqrt(w)[:,None,None]
        M = (L@X).reshape(-1,4)
        b = (L@xy[...,None]).reshape(-1)
        state,_,rank,_ = np.linalg.lstsq(M,b,rcond=None)
        if rank!=4:
            raise ValueError("singular replay")
        res = xy-X@state
        if step<steps-1:
            w = np.minimum(1.,6./(4.+((chol_inv@res[...,None])**2).sum((1,2))))
    A = np.eye(4)
    A[0,1] = A[2,3] = 2015.5-t.mean()
    state = A@state
    state[::2] += center_xy
    out = icrs_motion(state[::2],state[1::2],center)
    H = (out["state_jacobian"]@A@np.linalg.pinv(M)).reshape(4,n,2)
    H = np.einsum("pni,nij->pnj",H,L)
    native = np.einsum("pni,nij->pnj",H,j)
    scale,floor = np.asarray([law.get(k,[1.,50.]) for k in kind]).T
    hc = (native*(sig*scale[:,None]/np.sqrt(w[:,None]))[None]).reshape(4,n,2)
    hf = (native*(floor/np.sqrt(w))[None,:,None]).reshape(4,2*n)
    C = hf@hf.T
    for sel in [early,~early]:
        v = hc[:,sel].reshape(4,-1)
        C += v@v.T
    network = -H.reshape(4,-1)@net.transpose(0,2,1).reshape(2*n,48)
    network -= network.mean(axis=1,keepdims=True)
    colour = -H.reshape(4,-1)@p.reshape(2*n,-1)
    C += np.cov(network)+colour@colour.T
    return np.array(out["pm_icrs_masyr"]), C, H, w, network.T, np.linalg.solve(j,res[...,None])[...,0]


def correction(f,model):
    """Direct terms as SUBTRACTED E,N, not a refit of colours."""
    out = {s:np.zeros((len(f),2)) for s in ["dcr","static","mag"]}
    dom = {s:np.zeros(len(f),bool) for s in out}
    for (band,term,role),coeff in zip(model["terms"],model["coefficient"]):
        on = f.kind.eq(band)&f.pointlike.eq(role=="point")
        if term=="dcr":
            k = "dcr"
            m = (on&f.chrom&f.geom).to_numpy(bool)
            out[k][m] += f.loc[m,["ze","zn"]].to_numpy()*f.dc.to_numpy()[m,None]*coeff
        elif term=="ce":
            k = "static"
            m = (on&f.chrom).to_numpy(bool)
            out[k][m,0] += f.dc.to_numpy()[m]*coeff
        else:
            assert term in ("me","mn")
            k = "mag"
            m = (on&f.magok).to_numpy(bool)
            out[k][m,int(term=="mn")] += f.dm.to_numpy()[m]*coeff
        dom[k] |= m
    return out,dom


def compare(maxima,label,x,y,atol=1e-6,rtol=1e-7):
    np.testing.assert_allclose(x,y,atol=atol,rtol=rtol,err_msg=label,equal_nan=False)
    maxima[label] = max(maxima.get(label,0.),float(np.max(np.abs(x-y),initial=0.)))


def residuals(v,h,g,r,law):
    from deep_pm.astrometry import project,unproject
    from deep_pm.production_targets_v27 import physical_groups
    from deep_pm.unified_selection_v27 import observing_night
    from deep_pm.color_design_v26 import observing_geometry
    from astropy.time import Time
    from astropy.utils import iers
    iers.conf.auto_download = False
    maxima, pieces = {}, []
    assert g.physical_id.is_unique and h.detection_id.is_unique
    g = g.set_index("physical_id")
    h = h.set_index("detection_id")
    assert v.time_scale.eq("TT").all() and v.night.notna().all()
    night = observing_night(v)
    missing = night.isna()
    if missing.any():
        b = v[missing].copy()
        b["instrument"] = b.exposure_id.str.extract("(?i)(c4d|k4m|ksb)",expand=False)
        night.loc[missing] = observing_night(b)
    np.testing.assert_array_equal(night.astype(str),v.night.astype(str))
    group,_,component,index = physical_groups(v,r.prod.CTX[0])
    for x,y in [(group,v.group),(component,v.component),(index,v.gi0)]:
        np.testing.assert_array_equal(x,y)
    for k,f in v.groupby("component"):
        f = f.reset_index(drop=True)
        m,model = r.prod.CTX[1][int(k)],r.prod.CTX[2]
        center,J,(y,t,c,j,net,p),local,support,_,n0,coefdraw = r.panels(f,False)
        early = f.survey.eq("SDSS").to_numpy(bool)
        signs = f[["ze","zn"]].to_numpy(float)
        sig = f[["sigma_east_mas","sigma_north_mas"]].to_numpy(float)
        compare(maxima,"tt_jyear",t,Time(f.observation_time.to_numpy(),format="mjd",scale="tt").jyear,2e-10,0.)
        native = np.linalg.inv(j)
        compare(maxima,"w0_variance",native@c@native.transpose(0,2,1),
                np.eye(2)[None]*(sig**2+2500.)[:,:,None],1.e-5)
        raw = project(f.ra_deg,f.dec_deg,center)
        xy = unproject(raw,center)
        close = np.c_[((xy[:,0]-f.ra_deg+180.)%360.-180.)*np.cos(np.deg2rad(f.dec_deg)),xy[:,1]-f.dec_deg]
        compare(maxima,"project_roundtrip_mas",close*3.6e6,np.zeros_like(close),1.e-4)
        zero = m[2][f.gi0.to_numpy(int)]
        compare(maxima,"group_position_mas",f[["cx","cy"]].to_numpy(),raw-zero,1.e-4,0.)
        direct,dom = correction(f,model)
        compare(maxima,"J_direct_mas",J,raw-zero-(j@sum(direct.values())[...,None])[...,0],1.e-4,0.)
        compare(maxima,"T_local_mas",y,J-(j@local[:,0,:,None])[...,0],1.e-5,0.)
        compare(maxima,"draw48_mas",net,m[3][f.gi0.to_numpy(int)]+coefdraw+local[:,1:]@j.transpose(0,2,1))
        # Actual TT epochs and site coordinates. Only visits with a known instrument
        # have a geometric prediction. Preserve absent geometry explicitly.
        zf = f.assign(band=f.kind.astype(str).str.rsplit("/",n=1).str[-1])
        _,z,sec,_ = observing_geometry(zf,center)
        ok = f.geom.to_numpy(bool)
        if ok.any():
            zz = (native[ok]@z[ok,:,None])[...,0]
            compare(maxima,"zenith_tan",zz,signs[ok],1.e-4)
        hv = h.loc[f.detection_id]
        H = hv[["h"+str(i) for i in range(8)]].to_numpy().reshape(-1,4,2)
        w = hv.weight.to_numpy()
        res = np.zeros_like(y)
        at = np.r_[np.flatnonzero(~f.physical_id.duplicated()),len(f)]
        for i,l in zip(at[:-1],at[1:]):
            s = slice(i,l)
            a = g.loc[f.physical_id.iat[i]]
            assert l-i==a.nfit
            pm,cov,est,weight,R,res[s] = independent(y[s],t[s],c[s],j[s],net[s],p[s],early[s],sig[s],
                                                      law,f.kind.to_numpy()[s],center)
            compare(maxima,"irls_weight",weight,w[s])
            compare(maxima,"influence",est,H[s].transpose(1,0,2))
            compare(maxima,"PM_masyr",pm,np.array([a.E,a.N]))
            compare(maxima,"cov4",cov,np.asarray(a["cov"]).reshape(4,4))
            compare(maxima,"response",R,np.asarray(a["response"]).reshape(48,4),1e-5,1e-5)
            np.linalg.cholesky(cov)
        data = f[["physical_id","kind","pointlike","chrom","geom","magok","obs_gi","r","ze","zn","group"]].copy()
        data["band"] = data.kind.fillna("unknown")
        data["weight"] = w
        data["active"] = support[:,0]>0
        data["sec"] = sec
        data[["east","north"]] = res
        direct["group"] = (native@zero[...,None])[...,0]
        direct["local"] = local[:,0]
        for key,x in direct.items():
            data[key+"_e"],data[key+"_n"] = x.T
            if key in dom:
                data[key+"_nuse"] = dom[key]
        pieces.append(data)
    return maxima,pd.concat(pieces,ignore_index=True),int(missing.sum())


def describe(f):
    """In-sample diagnostics only. Medians and ρ are exposure weighted."""
    by = {}
    for (band,point),x in f.groupby(["band","pointlike"]):
        if x.physical_id.nunique()<10:
            continue
        q = dict(visits=len(x),sources=x.physical_id.nunique(),groups=x.group.nunique(),
                 active=x.active.sum(),missing_colour=x.obs_gi.isna().sum(),colour_ok=x.chrom.sum(),
                 mag_ok=x.magok.sum(),geometry_ok=x.geom.sum(),downweighted=x.weight.lt(.999999).sum(),
                 median_weight=x.weight.median(),effects={},orientation={})
        for k in ["group","local","dcr","static","mag"]:
            a = x[[k+"_e",k+"_n"]].to_numpy()
            active = x[k+"_nuse"] if k+"_nuse" in x else x.active if k=="local" else np.ones(len(x),bool)
            q["effects"][k] = dict(eligible=active.sum(),nonzero=np.any(a!=0,axis=1).sum())
            if x.physical_id[active].nunique()>=10:
                q["effects"][k].update(median_EN=np.median(a[active],axis=0),P68_length=np.quantile(
                    np.linalg.norm(a[active],axis=1),.68))
        u = x.loc[x.geom&x.chrom].copy()
        tang = np.hypot(u.ze,u.zn)
        u["parallel"] = (u.ze*u.east+u.zn*u.north)/tang.where(tang>0)
        u["perp"] = (-u.zn*u.east+u.ze*u.north)/tang.where(tang>0)
        for axis in ["ze","zn"]:
            for sign in [-1,1]:
                p = u[(u[axis]*sign)>0]
                if p.physical_id.nunique()<10:
                    continue
                dep = ["east","north","parallel","perp"]
                indep = ["r","obs_gi","sec"]
                q["orientation"][axis+str(sign)] = dict(n=len(p),sources=p.physical_id.nunique(),
                    residual_mas=p[dep].median().to_numpy(),median_r_gi_secz=p[indep].median().to_numpy(),
                    rho=p[dep+indep].corr(method="spearman",min_periods=10).loc[dep,indep].to_numpy())
        by[str(band)+"/"+("point" if point else "other")] = q
    return by


def run(args,dest,info):
    from deep_pm import wideaudit_v227 as a
    from deep_pm.catalogue_v227 import Catalogue
    from deep_pm.produce_v227 import r,grid,check_match
    from deep_pm.io import digest
    from deep_pm.split_v227 import sample,_stats
    from deep_pm.count_v227 import read
    a._init()
    cat = a.CAT = Catalogue(r.B/"v2.27/release.json")
    assert cat.signature==RELEASE
    batches = a._batch_map(cat)
    a.BATCH = batches
    frames,failures = [],{}
    for key in KEYS:
        try:
            frames.append(load_one(cat,key,a))
            print("members",key,len(frames[-1][0]),len(frames[-1][1]),flush=True)
        except Exception as exc:
            failures[key] = type(exc).__name__
            (dest/(key+".log")).write_text(traceback.format_exc())
    if not frames:
        raise ValueError("no usable input partition")
    v = pd.concat([x[1] for x in frames],ignore_index=True)
    g = pd.concat([x[0] for x in frames],ignore_index=True)
    assert g.physical_id.is_unique and v.detection_id.is_unique
    assert len(v)==g.nfit.sum()
    a.BATCH = {k:batches[k] for k in v.audit_batch.unique()}
    keys = [x[2]["partition"] for x in frames]
    info.update(readback=[x[2] for x in frames],failures=failures,sources=len(g),visits=len(v),
                branches=g.role.value_counts().to_dict(),states=g.status.value_counts().to_dict(),
                amendment=g.key_id.lt(0).sum(),at_wrap=((g.ra>=355)|(g.ra<5)).sum(),edges=g.edge.sum(),
                competition=g.competition.sum(),held=g.held.sum(),ref=g.reference_used.sum(),
                holdout_reference=g.holdout_reference.sum(),single=g.runs.eq(1).sum())
    near = g.iloc[[0,-1]].drop_duplicates("physical_id")
    got = cat.query(physical_id=near.physical_id.tolist()+["not-in-v227"],partitions=keys,
        columns=["ra","dec","pmra","pmdec","E","N","epoch","pm_e","pm_n","weight_version","error_version","zero_applied"])
    assert got.status.iat[-1]=="outside_selection"
    got = got.iloc[:-1]
    assert got.epoch.eq(2015.5).all() and got.weight_version.eq("W0").all()
    assert got.error_version.eq("repeat").all() and got.zero_applied.eq(False).all()
    for col in "physical_id ra dec pmra pmdec E N pm_e pm_n".split():
        np.testing.assert_array_equal(got[col].values,near[col].values)
    info["index_direct"] = len(got)
    info["law"] = law = read("v226_error")["law"]
    assert digest(r.P/"error.json")==digest(Path("results/summary/v226_error.json"))
    r.base()
    print("loaded original frame",flush=True)
    info["network"] = a._networks(v,args.workers,r,grid)
    del v["audit_batch"]
    print("loaded T nodes",info["network"],flush=True)
    replay,h,d,l = sample(v,law,args.workers)
    assert len(replay)==len(g) and replay.physical_id.is_unique
    check_match(replay,g)
    delta = {}
    truth = g.set_index("physical_id").loc[replay.physical_id]
    for k in "cov response parts photo ra dec E N".split():
        delta[k] = np.max(abs(np.stack(replay[k])-np.stack(truth[k])))
    info["reference_replay_abs_max"] = delta
    info["joint_cov_abs_max"] = d.joint_delta.max() if len(d) else None
    info["splits"] = {}
    for df,field in [(d,"method"),(l,"side")]:
        if not len(df):
            continue
        stack = df.merge(g[["physical_id","role","runs"]],on="physical_id",validate="many_to_one")
        assert len(stack)==len(df)
        stack["mode"] = np.where(stack.runs.eq(1),"one","many")
        for (role,mode,name),p in stack.groupby(["role","mode",field]):
            if p.physical_id.nunique()>=10:
                lab = name if field=="method" else ["held_SDSS_mas","held_NSC_mas"][int(name)]
                info["splits"]["/".join([role,mode,lab])] = _stats(p.assign(inv_pi=1.),True)
    print("split replay",len(d),len(l),flush=True)
    maxima,res,missing = residuals(v,h,g,r,law)
    info["independent_abs_max"] = maxima
    info["site_fallback"] = missing
    info["visit_summary"] = describe(res)
    info["diagnostic_order"] = dict(rows=["E","N","parallel to zenith","perp"],columns=["r","g-i","sec(z)"],
                                    coefficient="Spearman",units="mas",selection="geometry and colour supported")
    info["terms"] = list(zip(r.prod.CTX[2]["terms"],r.prod.CTX[2]["coefficient"]))
    info["anchor_sha256"] = dict(lock=digest(r.B/"v2.12/lock.json"),T=digest(r.D/"T_positions.json"),
                                  error=digest(r.P/"error.json"))
    if args.raw:
        try:
            info["raw_visits"] = a._original(g.copy(),v,r.B/"v2.23/release.json")
        except Exception as exc:
            failures["native_subset"] = type(exc).__name__
            (dest/"native.log").write_text(traceback.format_exc())
    assert Catalogue(r.B/"v2.27/release.json").signature==RELEASE
    info["status"] = "partial" if failures else "passed"


def main():
    from deep_pm.unified_model_v212 import clean
    from deep_pm.io import digest
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",required=True,type=Path)
    parser.add_argument("--workers",type=int,default=4)
    parser.add_argument("--raw",action="store_true",help="Check a small v2.23 native sample as well")
    args = parser.parse_args()
    if not (os.getenv("SLURM_JOB_ID") and __debug__ and 1<=args.workers<=8):
        raise RuntimeError("requires an allocated NERSC job with assertions enabled")
    root = Path(os.environ["PSCRATCH"]).resolve()/"deep-proper-motion"
    dest = args.out.resolve()
    dest.relative_to(root/"v2.28")
    dest.mkdir(mode=0o700,parents=True,exist_ok=False)
    path = Path(__file__).resolve()
    start = time.monotonic()
    os.chdir(root/"v2.27/run")
    info = dict(code_sha256=digest(path),release=RELEASE,requested=KEYS,workers=args.workers,
        selection="stratified deterministic probes + structural QA, no population inference",seed=SEED)
    try:
        run(args,dest,info)
        assert info["code_sha256"]==digest(path)
    except Exception as exc:
        info.update(status="failed",error=type(exc).__name__)
        (dest/"failure.log").write_text(traceback.format_exc())
        raise
    finally:
        info.update(wall=time.monotonic()-start,maxrss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                    largest_child_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
        (dest/"replay.json").write_text(json.dumps(clean(info),allow_nan=False,indent=2)+"\n")
        print("replay status",info["status"],"seconds",info["wall"],flush=True)


if __name__=="__main__":
    main()
