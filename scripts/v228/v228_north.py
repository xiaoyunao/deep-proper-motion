"""v2.28 §4.3(5). Frozen pre-outcome common-support contrasts, no catalogue correction.

The field, arm and membership are fixed before evaluating any measured motion.
run/night identify the first listed early/late group of each v2.23 source.
Neither is claimed to encode a complete physical visit history.
"""
import argparse
import json
import os
from pathlib import Path
if __name__ == "__main__":
    for name in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[name]="1"

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
import v228_pairs as vp

SEED=228
DRAWS=2000
EXPECTED=dict(spectra="a0826c710787ba08618eb81b79b213f38d52d5e6e8c6147284aef6c0de9df41f",
              old="2e6ef1de7ff80f21aa1d413e766eb4b242028318579cd20aad1e89daf4f223d2",
              incremental="991f1ec1fa0124676ab2ce9f1bf86bd6abdb34f3c5f0ee933a4f93830a925dd2")
BASE="sky8 mag_half gi runs baseline nights cam pointlike z".split()
MORPH=BASE+["sd6","star"]
LEVELS=dict(redshift=BASE,morph=MORPH,run=MORPH+["run"],
            run_night=MORPH+["run","night"],run_night_dom=MORPH+["run","night","dom"])

def sky(a,d):
    a,d=np.deg2rad(a),np.deg2rad(d)
    return np.column_stack((np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)))

def recover(sky_old,ra,dec,z,allowed,warn,workers):
    """One-to-one redshift labels on the whole old spectral parent, before any J/T cut."""
    scale=3600*180/np.pi
    tree=cKDTree(sky(ra,dec))
    dist,idx=tree.query(sky_old,k=2,distance_upper_bound=2*np.sin(.81/(2*scale)),workers=workers)
    sep=2*scale*np.arcsin(np.minimum(1,dist/2))
    hit=sep[:,0]<=.5
    split=hit&((sep[:,1]-sep[:,0])>.3)
    i=np.flatnonzero(split)
    j=idx[i,0]
    unique=np.bincount(j,minlength=len(z))[j]==1
    ok=unique&allowed[j]
    chosen=np.full(len(hit),np.nan)
    flags=np.zeros(len(hit),bool)
    chosen[i[ok]]=z[j[ok]]
    flags[i[ok]]=warn[j[ok]]
    return chosen,flags,dict(total=len(z),parent=len(hit),nearest=hit.sum(),
        rival=(hit&~split).sum(),collision=(~unique).sum(),isolation_veto=(unique&~allowed[j]).sum(),
        retained=ok.sum(),warning_on_retained=flags.sum())

def redshifts(q,paths,workers):
    old=pd.read_parquet(paths["old"],columns=["origin","ra","dec"])
    mh=pd.read_parquet(paths["nominal"],columns=["ra","dec","Z","ZWARN","isolated_target","prior_nominal_neighbor"])
    add=pd.read_parquet(paths["incremental"],columns=["q","Z","ZWARN"])
    vp.require((len(old),len(mh),len(add))==(1756353,2986481,1306904),"parent shape")
    g=mh.loc[~mh.prior_nominal_neighbor].reset_index(drop=True)
    np.testing.assert_array_equal(np.flatnonzero(g.isolated_target)+len(old),add.q.to_numpy())
    np.testing.assert_array_equal(g.loc[g.isolated_target,"Z"].to_numpy(),add.Z.to_numpy())
    n=len(old)+len(g)
    del g
    pos=sky(old.ra.to_numpy(),old.dec.to_numpy())
    z_m,wm,out_m=recover(pos,mh.ra.to_numpy(),mh.dec.to_numpy(),mh.Z.to_numpy(float),
                         mh.isolated_target.to_numpy(bool),mh.ZWARN.ne(0).to_numpy(bool),workers)
    del mh
    z_d=np.full(len(old),np.nan)
    wd=np.zeros(len(old),bool)
    out_d={"available":False}
    if "dr16q" in paths:
        from astropy.io import fits
        with fits.open(paths["dr16q"],memmap=True,character_as_bytes=True) as h:
            t=h[1].data
            vp.require(len(t)==750414,"DR16Q parent")
            wn="ZWARNING" if "ZWARNING" in t.names else None
            z_d,wd,out_d=recover(pos,np.array(t["RA"],float),np.array(t["DEC"],float),np.array(t["Z"],float),
                           np.ones(len(t),bool),np.array(t[wn])!=0 if wn else np.zeros(len(t),bool),workers)
            out_d.update(available=True,warning_field=wn)
            del t
    md=np.isfinite(z_d)&(z_d>=0)
    mm=np.isfinite(z_m)&(z_m>=0)
    # No PMs in redshift arbitration. Conflicts keep the source but label z unknown.
    conflict=md&mm&(np.abs(z_d-z_m)>.1)
    use_d=md&(~mm|old.origin.isin(["DR16Q","both"]).to_numpy())&~conflict
    use_m=mm&~use_d&~conflict
    z=np.full(n,np.nan)
    label=np.zeros(n,np.uint8)
    warn=np.zeros(n,bool)
    for use,values,w,code in [(use_d,z_d,wd,1),(use_m,z_m,wm,2)]:
        a=np.flatnonzero(use)
        z[a]=values[a]
        label[a]=code
        warn[a]=w[a]
    label[np.flatnonzero(conflict)]=4
    added=add.q.to_numpy(np.int64)
    z[added]=add.Z.where(add.Z>=0).to_numpy(float)
    label[added]=3
    warn[added]=add.ZWARN.ne(0).to_numpy(bool)
    hist=pd.read_parquet(paths["spectra"],columns=["external","q","valid"])
    vp.require(len(hist)==2753187 and hist.external.is_unique and hist.q.is_unique and hist.valid.all(),
               "spectroscopy keys")
    ix=pd.Index(hist.external).get_indexer(q.physical_id)
    vp.require((ix>=0).all(),"spectral join")
    ids=hist.q.to_numpy(np.int64)[ix]
    vp.require(((ids>=0)&(ids<n)).all() and np.isin(ids[ids>=len(old)],added).all(),
               "spectral ordinal outside archived coverage")
    info=dict(archive=out_d,matterhorn=out_m,both_on_old=(md&mm).sum(),discrepant=conflict.sum(),
              increments=len(added),n_A_spec=len(ids),available_A=np.isfinite(z[ids]).sum(),
              provenance_A=np.bincount(label[ids],minlength=5),
              provenance_names=["missing","DR16Q","Matterhorn_on_old","Matterhorn_incremental","conflict"],
              warning_A=warn[ids].sum())
    return z[ids],label[ids],warn[ids],info

def rank_boot(x,w,ib,bag):
    """Weighted inverse ECDF medians under repeated sky cells, without n × draws copies."""
    order=np.argsort(x)
    x,w,ib=x[order],w[order],ib[order]
    chunk=256
    ng=(len(x)+chunk-1)//chunk
    hist=np.zeros((bag.shape[1],ng))
    np.add.at(hist,(ib,np.arange(len(x))//chunk),w)
    cum=np.cumsum(bag@hist,axis=1)
    target=cum[:,-1]/2
    col=np.argmax(cum>=target[:,None],axis=1)
    rem=target-np.where(col>0,cum[np.arange(len(col)),col-1],0.)
    loc=chunk*col[:,None]+np.arange(chunk)
    mask=loc<len(x)
    loc=np.minimum(loc,len(x)-1)
    c=np.cumsum(bag[np.arange(len(col))[:,None],ib[loc]]*w[loc]*mask,axis=1)
    pos=(c<rem[:,None]-1.e-13).sum(1)
    return x[np.minimum(len(x)-1,chunk*col+np.minimum(chunk-1,pos))]

def summary(y,w):
    return dict(mean=w@y,median=np.array([vp.quant(col,w) for col in y.T]))

def arm(values,idx,w):
    out=dict(n=len(idx))
    if len(idx)<10:
        return out
    w=w/w.sum()
    out.update(effective=1/(w@w),max_share=w.max(),max_relative=len(idx)*w.max())
    out["measures"]={k:summary(a[idx],w) for k,a in values.items()}
    return out

def ci(b,first,other,x):
    """Conditional intervals on fixed cells. No bootstrap re-selection of matching strata."""
    ii,w=first
    jj,h=other
    codes,index=np.unique(np.r_[b[ii],b[jj]],return_inverse=True)
    block=index.reshape(-1)[:len(ii)]
    other_block=index.reshape(-1)[len(ii):]
    size=len(codes)
    p=np.bincount(block,weights=w,minlength=size)
    q=np.bincount(other_block,weights=h,minlength=size)
    np.testing.assert_allclose(p,q,atol=1e-11,rtol=0.)
    info=dict(sky8=size,largest=p.max(),effective_blocks=1/(p@p))
    if size<5 or min(len(ii),len(jj))<10:
        return info
    bags=np.random.default_rng(SEED).multinomial(size,np.full(size,1/size),DRAWS).astype(float)
    den=bags@p
    vp.require((den>0).all(),"empty sky draw")
    info.update(draws=DRAWS,maximum_draw_share=np.max((bags*p)/den[:,None]))
    vals={}
    for name,m in x.items():
        if name=="TminusJ":
            continue
        for a,axis in enumerate("EN"):
            one=m[ii,a]
            two=m[jj,a]
            total=np.bincount(block,weights=w*one,minlength=size)-np.bincount(other_block,weights=h*two,minlength=size)
            mean=bags@total/den
            b1=rank_boot(one,w,block,bags)
            b2=rank_boot(two,h,other_block,bags)
            vals[name+"_"+axis]=dict(B_median=np.quantile(b1,[.025,.975]),
                                   rejected_median=np.quantile(b2,[.025,.975]),
                                   median_delta=np.quantile(b1-b2,[.025,.975]),
                                   mean_delta=np.quantile(mean,[.025,.975]))
    info["marginal95"]=vals
    return info

def balance(codes,idx,keep,data,fields,interval):
    a=np.column_stack([codes[k][idx] for k in fields]).astype(np.int32)
    ident=np.ascontiguousarray(a).view("V"+str(a.dtype.itemsize*a.shape[1])).ravel()
    code=np.unique(ident,return_inverse=True)[1].reshape(-1)
    total=np.bincount(code)
    sel=keep[idx]
    yes=np.bincount(code[sel],minlength=len(total))
    no=total-yes
    shared=(yes>0)&(no>0)
    common=shared[code]
    out=dict(cells=len(total),shared=shared.sum(),supported=common.sum(),fraction=common.mean())
    groups=[]
    for key,use,count in [("B",sel,yes),("rejected",~sel,no)]:
        valid=use&common
        j=idx[valid]
        w=total[code[valid]]/count[code[valid]]
        if len(w):
            w/=w.sum()
            np.testing.assert_allclose(np.bincount(code[valid],weights=w,minlength=len(total))[shared],
                                       total[shared]/total[shared].sum(),atol=1e-12,rtol=0)
        groups.append((j,w))
        r=out[key]=arm(data,j,w)
        r.update(parent=use.sum(),fraction=len(j)/max(1,use.sum()),
                 missing_redshift=(codes["z"][j]<0).sum(),missing_color=(codes["gi"][j]<0).sum())
        if len(j)>=10:
            r["unweighted_common"]={k:dict(median=np.median(m[j],axis=0),mean=m[j].mean(0))
                                      for k,m in data.items()}
    if min(len(g[0]) for g in groups)>=10:
        out["B_minus_rejected"]={k:{s:out["B"]["measures"][k][s]-out["rejected"]["measures"][k][s]
                                  for s in ("mean","median")} for k in data}
        if interval:
            out["blocks"]=ci(codes["sky8"],*groups,data)
    return out

def binned(values,cuts):
    v=np.asarray(values,float)
    return np.where(np.isfinite(v),np.searchsorted(cuts,v,side="right"),-1)

def fields(q,z,dom):
    import healpy as hp
    return dict(sky8=hp.ang2pix(8,q.ra_deg.to_numpy(float),q.dec_deg.to_numpy(float),lonlat=True,nest=False),
                mag_half=np.floor(q.r.to_numpy(float)*2),
                gi=binned(q.obs_gi,[.5,1.5]),baseline=binned(q.baseline,[15]),
                runs=binned(q.runs,[2]),nights=binned(q.nights,[2,5]),
                z=binned(z,[1,2]),star=binned(q.star,[.8]),sd6=q.sd6.to_numpy(bool),
                pointlike=q.pointlike.to_numpy(bool),run=pd.factorize(q.run)[0],
                night=pd.factorize(q.night)[0],cam=pd.factorize(q.cam)[0],dom=pd.factorize(dom)[0])

def analyze(q,z,label,warn,dom):
    codes=fields(q,z,dom)
    keep=q.passes.eq(127).to_numpy()
    ctrl=(q.clean_spec&q.role.eq("control")&~(q.seen25|q.seen26)&q.pointlike).to_numpy(bool)
    test=q.fresh_point.to_numpy(bool)
    vp.require(not np.any(test&ctrl),"cohort overlap")
    bright=q.r.lt(21).to_numpy()
    faint=(q.r.ge(22)&q.r.lt(23)).to_numpy()
    joint=q.matched.to_numpy(bool)
    values={k:q[f].to_numpy(float) for k,f in vp.XY.items()}
    values["TminusJ"]=values["T"]-values["J"]
    result=dict(masks=LEVELS,n=len(q),missing_group_keys={k:(codes[k]<0).sum() for k in ("run","night","cam","dom")},
        notes=["mas/yr, E then N. TminusJ is per-object change. Deltas contrast B minus rejected.",
               "qso.parquet test fresh_point and clean control pointlike excluding seen25/26. No PM or tail cuts.",
               "Cells use fixed J RING8, floor(2*r), g-i edges .5/1.5, baseline 15 yr, runs 2, nights 2/5, exact instrument set, pointlike, z 1/2. Missing category retained.",
               "Morph includes SDSS type6 and NSC CLASS_STAR >=.8. B requires both. Lack of overlap cannot identify a direct selection effect.",
               "run and night are first listed SDSS run and first listed NSC group night (v2.23), not complete multi-visit histories. dom=dominant physical group by T influence.",
               "Each arm weighted to pooled counts in common cells. Inverse-ECDF weighted median. 'unweighted_common' uses ordinary median.",
               "Intervals are conditional marginal 95% by common RING8 multinomial resampling after fixing cells. Both arms use identical sky draws. No causal or absolute correction.",
               "Redshift keys from nominal spectral positions within .5 arcsec, rival gap >.3 arcsec, unique assignments over full old population. Matterhorn requires isolated_target. DR16Q preferred on DR16Q/both.",
               "Incremental spectra use exact q and Z. Missing or negative Z and |DR16Q−Matterhorn|>.1 conflicts use missing cell. Warnings flagged, never vetoed."],
        seed=SEED,draws=DRAWS,comparisons={})
    zrow=[]
    for k,sel in [("all",np.ones(len(q),bool)),("test",test),("control",ctrl)]:
        for band,cut in [("bright",bright),("21",q.r.ge(21).to_numpy()&q.r.lt(22).to_numpy()),("22",faint)]:
            idx=np.flatnonzero(sel&cut)
            for attr,states in [("z",codes["z"]),("origin",label),("warn",warn.astype(int))]:
                for val in np.unique(states[idx]):
                    which=idx[states[idx]==val]
                    for stage,subset in [("all",which),("B",which[keep[which]])]:
                        j=subset[joint[subset]]
                        row=dict(layer=k,band=band,attribute=attr,state=val,selection=stage,n=len(subset),joint=len(j))
                        for key,group in [("T",subset),("J",subset),("matched_X",j),("matched_J",j),("matched_T",j)]:
                            if len(group)>=10:
                                z1=values[key[-1]][group]
                                row[key]=dict(median=np.median(z1,axis=0),mean=z1.mean(0),p68=np.quantile(np.hypot(*z1.T),.68))
                        zrow.append(row)
            if k=="all":
                continue
            for name,ids in [("all",idx),("paired",idx[joint[idx]])]:
                key="_".join((k,band,name))
                data={k:v for k,v in values.items() if name=="paired" or k!="X"}
                dest=result["comparisons"][key]=dict(n=len(ids),B=keep[ids].sum(),
                    known_z=np.isfinite(z[ids]).sum(),known_color=(codes["gi"][ids]>=0).sum(),levels={})
                if not len(ids):
                    continue
                for arm_id,s in [("parent",ids),("raw_B",ids[keep[ids]]),("raw_rejected",ids[~keep[ids]])]:
                    dest[arm_id]=arm(data,s,np.ones(len(s)))
                for lvl,keys in LEVELS.items():
                    dest["levels"][lvl]=balance(codes,ids,keep,data,keys,
                           lvl in ("redshift","morph","run_night") and band!="21")
                vp.trace(key,len(ids),[r["supported"] for r in dest["levels"].values()])
    result["spectra"]=zrow
    return result

def run(args):
    if not os.getenv("SLURM_JOB_ID"):
        raise RuntimeError("use a Slurm allocation for empirical inputs")
    root=args.root.resolve()
    args.out.resolve().relative_to((root/"v2.28").resolve())
    if args.out.exists():
        raise FileExistsError(args.out)
    args.quality=root/"v2.23/private_quality_frozen.parquet"
    args.pilot=False
    q,check,_,full=vp.load_input(args)
    vp.require(full,"full census required")
    files=dict(spectra=root/"v2.9/adopted/v2.8/adoption/science/private_spectra.parquet",
               old=root/"v2.4/joint/assessment/qso/private_final_spectral_pairing.parquet",
               nominal=root/"v2.6/private_spectra/matterhorn_nominal.parquet",
               incremental=root/"v2.6/private_spectra/incremental_three.parquet")
    if args.dr16q:
        files["dr16q"]=args.dr16q
    before={k:vp.stamp(p) for k,p in files.items()}
    signatures={k:vp.sha(p) for k,p in files.items()}
    for k in EXPECTED:
        vp.require(signatures[k]==EXPECTED[k],k+" signature mismatch")
    vp.trace("recovering archive redshifts")
    z,label,warn,info=redshifts(q,files,args.workers)
    vp.require(all(before[k]==vp.stamp(p) for k,p in files.items()),"archive changed")
    vp.trace("redshift",info)
    dom=pd.read_parquet(args.qso_dir/"qso.parquet",columns=["physical_id","dom"])
    vp.require(dom.physical_id.equals(q.physical_id),"dominant group order")
    result=analyze(q,z,label,warn,dom.dom)
    result.update(inputs=signatures,qso_sha=check["qso_sha256"],release=vp.RELEASE,
                  script=vp.sha(__file__),paired=vp.sha(vp.__file__),quality=vp.QUALITY,
                  redshift=info)
    vp.require(result["comparisons"]["test_22_all"]["B"]==4603,"faint B count")
    with args.out.open("x") as f:
        json.dump(vp.clean(result),f,allow_nan=False,ensure_ascii=False)
    vp.trace("saved",vp.sha(args.out))

def self_test():
    rng=np.random.default_rng(123)
    for n in (53,254,256,259,500,1200):
        block=np.arange(n)%7
        vals=rng.normal(size=n)
        w=rng.random(n)
        w/=w.sum()
        bag=rng.multinomial(7,np.full(7,1/7),200).astype(float)
        got=rank_boot(vals,w,block,bag)
        expected=[vp.quant(vals,w*row[block]) for row in bag]
        np.testing.assert_array_equal(got,expected)
    ra=np.array([0.,5.,180.,300.])
    refs=sky(np.array([359.99998,5.,5.000001,180.,300.3]),np.zeros(5))
    z,_,info=recover(refs,ra,np.zeros(4),np.arange(4.),np.array([1,1,0,1],bool),
                    np.zeros(4,bool),1)
    vp.require(np.isfinite(z).sum()==1 and z[0]==0 and info["collision"]==2 and info["isolation_veto"]==1,"sky uniqueness")
    n=600
    cell=np.repeat(np.arange(20),30)
    codes={k:cell for k in LEVELS["run_night_dom"]}
    take=(np.arange(n)%30)<=cell
    values=np.column_stack([cell+take,2*cell-take])
    summary0=balance(codes,np.arange(n),take,{"T":values},MORPH,True)
    np.testing.assert_allclose(summary0["B_minus_rejected"]["T"]["mean"],[1,-1],atol=1.e-10)
    np.testing.assert_allclose(summary0["blocks"]["marginal95"]["T_N"]["mean_delta"],[-1,-1],atol=1.e-10)
    codes["sd6"]=take
    empty=balance(codes,np.arange(n),take,{"T":values},MORPH,True)
    vp.require(empty["supported"]==0 and not empty["shared"],"empty support")
    print("PASS weighted bootstrap, arm masses, matched contrast, no support, RA wrap, collisions")

if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--self-test",action="store_true")
    cli.add_argument("--root",type=Path)
    cli.add_argument("--qso-dir",type=Path)
    cli.add_argument("--out",type=Path)
    cli.add_argument("--dr16q",type=Path)
    cli.add_argument("--workers",type=int,choices=range(1,5),default=4)
    arg=cli.parse_args()
    if arg.self_test:
        self_test()
    else:
        run(arg)
