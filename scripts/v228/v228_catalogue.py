"""v2.28 private census, using the signed v2.27 reader and historical role checks.

Run on a compute node with the pinned v2.27 project on PYTHONPATH, e.g.
python -B v228_catalogue.py --entry "$b/v2.27/release.json" --out "$b/v2.28/pilot" --pilot 3
Use a fresh private output path and omit --pilot for all partitions. Packed IDs
consume 32 bytes per A row (~7.83 GiB) plus the role index and sort workspace.
checks.json is written last. Never distribute the per-object Parquet or pilot.
"""
import argparse
from collections import Counter, deque
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import os
from pathlib import Path
import time

if __name__ == "__main__":
    for var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "BLIS_NUM_THREADS"):
        os.environ[var] = "1"

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

RELEASE = "2ff18ee3bab1cd3da56ba26ff2d546a1869c5ac5bed87e5dc3c867b1ca1ecffa"
# Unit vector of Galactic north in ICRS (Astropy 7.2 Galactic -> ICRS).
POLE = (-0.8676661375596585, -0.19807633727300056, 0.45598381368730206)
STATES = ("processed", "partial", "no_local")
LAYERS = ("A", "B", "C", "stars", "stars_B", "stars_C", "spec", "fresh_point")
FLOW = dict(n=262680024, b=73920227, c=23542832, visits=4467749371,
            single=149087316, stars=88435513, stars_B=72764551,
            n_qso=2325668, clean_spec=2122404, fresh=242061, fresh_point=195889,
            fresh_point_21=59294, fresh_point_22=25595, nights_changed=159482)
ADDITIONAL_CHECKS = dict(C_multi_full=11027923, warning_high_lever=4, moved=324,
                         strict_held=2608461, held_no_spec=13490423)
ROLES = dict(control=1223804, dev=603210, excluded=180223, test=318431)
ABC = ((256252708, 1347389, 5079927), (70417902, 766181, 2736144),
       (22485691, 184188, 872953))
FLAGS = "spec reserve trained confirmed seen25 seen26".split()
# Explicit output types avoid all-null/batch-dependent Arrow inference.
TEXT = "physical_id origin partition run cam bands dom status historical_role role".split()
INT = ("component key_id owner_cell actual_cell passes sdss_runs nsc_nights runs nights "
       "nfit early active_s active_n").split()
FLOAT = ("ra_deg dec_deg ra dec pm_e pm_n E N r obs_gi star span_years baseline "
         "ve vn en neff lever b_J_deg b_T_deg").split()
BOOL = ("pointlike sd6 competition reference_used holdout_reference held spec layer_b layer_c "
        "reserve trained confirmed seen25 seen26 old clean_spec fresh fresh_point good group_warning edge").split()
SCHEMA = pa.schema([(name, kind) for cols, kind in
                    ((TEXT, pa.string()), (INT, pa.int64()), (FLOAT, pa.float64()), (BOOL, pa.bool_()))
                    for name in cols])
DERIVED = set("partition role reserve trained confirmed seen25 seen26 old clean_spec fresh fresh_point good b_J_deg b_T_deg".split())
READ = [c for c in SCHEMA.names if c not in DERIVED]


def check(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as fp:
        for data in iter(lambda: fp.read(8 * 1024**2), b""):
            h.update(data)
    return h.hexdigest()


def sin_b(ra, dec):
    a, d = np.radians(np.asarray(ra, float)), np.radians(np.asarray(dec, float))
    check(np.isfinite(a).all() and (np.abs(d) <= np.pi / 2).all(), "invalid ICRS direction")
    return np.cos(d) * (POLE[0] * np.cos(a) + POLE[1] * np.sin(a)) + POLE[2] * np.sin(d)


# Mutually exclusive bins are integer-encoded for one pass. The last axis
# denotes the highest cumulative observing-information cut met, independent
# of the fitted proper motion and all external outcomes.
STEPS = ('n','full','multi','ten','two','five')
EDGES = {'r': [20,21,21.5,22,22.5,23,23.5], 'obs_gi': [0,.5,1,1.5,2,2.5],
         'baseline': [5,10,15,20], 'span_years':[5,10,15,20],
         'runs':[2,3,5,10], 'nights':[2,3,5,10,20], 'nsc_nights':[2,3,5,10,20],
         'b_J_deg': [-60,-30,-15,0,15,30,60], 'dec_deg':[0],
         'lever':[.3,.5,.6,.7,.8]}
SHAPE = (3,2,3,6)  # [A-B/B-C/C, stellar, support, last cut]
K = int(np.prod(SHAPE))


def step(rows):
    """0=all, 1=full support, 2=also >=2 scans, 3=also >=10 yr,
    4=also >=2 NSC nights, 5=also >=5 NSC nights. No velocity cut."""
    ok = rows.status.eq('processed').to_numpy(bool)
    v = ok.astype('int8')
    for selected in (rows.runs.ge(2), rows.baseline.ge(10), rows.nights.ge(2), rows.nights.ge(5)):
        ok = ok & selected.to_numpy(bool)
        v += ok
    return v


def select(rows, layer='A', stellar=False, minimum=0):
    """Public helper for signed Catalogue.iter_parts() rows."""
    from deep_pm.catalogue_v227 import candidates
    check(layer in ('A','B','C') and minimum in range(6), 'bad requested scope')
    m = step(rows) >= minimum
    if layer != 'A':
        m &= rows['layer_'+layer.lower()].to_numpy(bool)
    if stellar:
        m &= (candidates(rows) & ~rows.spec).to_numpy(bool)
    return m


def stratum(values, edges):
    vals = np.asarray(values, float)
    ix = np.searchsorted(edges, vals, side='right')
    ix[~np.isfinite(vals)] = len(edges)+1
    return ix, [str(e) for e in ['lt'+str(edges[0]), *edges, 'NA']]



# Use the same tile-at-1-degree, 20x20 sampling convention as v2.23.
# A bit denotes occurrence, never multiplicity. Collisions OR within/across batches.
MASK_COLUMNS = ('A','B','C','stars','stars_B','stars_C','full','partial',
                'no_local','multi','ten','two','five','spec','fresh_point','strict_held')

def fine_masks(f,stars,state,sel,strict):
    x=(f.ra_deg.to_numpy(float)%360 *20).astype('i4')
    y=np.minimum(3599, ((f.dec_deg.to_numpy(float)+90.)*20).astype('i4'))
    tile = (x//20 + 360*(y//20))*400 + (y%20)*20 + x%20
    b=f.layer_b.to_numpy(bool)
    c=f.layer_c.to_numpy(bool)
    s=np.asarray(stars,bool)
    flags=np.ones(len(f),np.uint16)
    for j,active in enumerate((b,c,s,s&b,s&c,state==0,state==1,state==2,
                               sel>=2,sel>=3,sel>=4,sel>=5,f.spec,f.fresh_point,strict),1):
        flags |= np.asarray(active,np.uint16)<<j
    inverse, pixels=pd.factorize(tile,sort=False)
    values=np.zeros(len(pixels),np.uint16)
    np.bitwise_or.at(values,inverse,flags)
    return pixels,values


def array_summary(f, stars, sb, state, keep, counts, raster=False):
    import healpy as hp
    sel = step(f)
    base = f.layer_b.to_numpy(int) + f.layer_c.to_numpy(int)
    kind = ((base*2 + np.asarray(stars,int))*3 + state)*6 + sel
    data = {}
    def add(name, ix, labels):
        m = np.bincount(np.asarray(ix,int)*K + kind, minlength=len(labels)*K).reshape(-1,K)
        data[name] = labels, m
    for name, edges in EDGES.items():
        x = np.degrees(np.arcsin(np.clip(sb[0],-1.,1.))) if name=='b_J_deg' else f[name]
        add(name,*stratum(x,edges))
    for name in ('cam','bands','component'):
        vals, groups = pd.factorize(f[name].fillna('?') if name!='component' else f[name], sort=False)
        check(vals.min()>=0, 'missing component')
        add(name,vals,list(map(str,groups)))
    add('competition',f.competition,['isolated','contested'])
    add('competition_edge',2*f.competition.to_numpy(int)+f.edge.to_numpy(int),
        ['isolated','isolated_edge','contested','contested_edge'])
    high = f.lever.to_numpy(float)>.8
    bits = f.reference_used.to_numpy(int)+2*f.competition.to_numpy(int)+4*high+8*(state!=0)
    add('warning_bits',bits,list(map(str,range(16))))
    counts['warning_errors'] += int(np.count_nonzero(f.group_warning.to_numpy(bool)!=(bits!=0)))
    counts['warnings'] += int((bits!=0).sum())
    counts['warning_competition'] += int(f.competition.sum())
    counts['warning_reference'] += int(f.reference_used.sum())
    counts['warning_high_lever'] += int(high.sum())
    counts['warning_local'] += int(np.count_nonzero(state))
    counts['warning_high_full'] += int((high & (state==0)).sum())
    for bound in (.5,.7,.8):
        large = f.lever.to_numpy(float)>bound
        for tag, partial in [('early',f.active_s<f.early),('late',f.active_n<f.nfit-f.early)]:
            lost = partial.to_numpy(bool)
            counts[f'lever_gt{bound}_{tag}_some_fallback'] += int((large&lost).sum())
            counts[f'lever_gt{bound}_{tag}_covered'] += int((large&~lost).sum())
    counts['early_active'] += int(f.active_s.sum())
    counts['late_active'] += int(f.active_n.sum())
    counts['early_visits'] += int(f.early.sum())
    counts['revised'] += int(f.key_id.lt(0).sum())
    counts['edge'] += int(f.edge.sum())
    counts['moved'] += int(f.owner_cell.ne(f.actual_cell).sum())
    counts['C_multi_full'] += int((f.layer_c & (sel>=2)).sum())
    counts['C_multi_full_stars'] += int((f.layer_c & stars & (sel>=2)).sum())
    counts['span_changes_gt1e-6'] += int((f.span_years-f.baseline).abs().gt(1.e-6).sum())
    for bit, actual in [(1,f.r.lt(23.5)),(2,f.sd6),(4,f.star.ge(.8)),(8,~f.competition),
                        (16,~f.reference_used),(32,f.span_years.ge(10))]:
        counts['pass_mismatch_'+str(bit)] += int(((f.passes & bit).ne(0)!=actual.fillna(False)).sum())
    counts['mismatch64_if_T'] += int(((f.passes & 64).ne(0)!=(f.ve.le(100)&f.vn.le(100))).sum())
    ring = hp.ang2pix(64,f.ra_deg.to_numpy(float),f.dec_deg.to_numpy(float),lonlat=True)
    local, cells = pd.factorize(ring,sort=False)
    add('sky',local,cells)
    # Separate additive validation object counts; never use an observed object
    # density as a geometric effective survey area.
    held = (f.held & ~f.spec).to_numpy(bool)
    strict = (keep & f.role.eq('galaxy') & ~f.spec & ~f.old).to_numpy(bool)
    counts['held_no_spec'] += int(held.sum())
    counts['strict_held'] += int(strict.sum())
    counts['strict_outside_held'] += int((strict & ~held).sum())
    counts['no_spec_no_holdout'] += int((held & ~f.holdout_reference.to_numpy(bool)).sum())
    data['external'] = cells, np.stack([np.bincount(local[mask],minlength=len(cells))
                    for mask in (f.spec.to_numpy(bool),f.fresh_point.to_numpy(bool),held,strict)],axis=1)
    if raster:
        data['raster']=fine_masks(f,stars,state,sel,strict)
    heldcols = ['pm_e','pm_n','E','N','ve','vn','en','r']
    save = held | strict
    panel = (f.loc[save,heldcols].to_numpy(float), np.column_stack([held[save],strict[save],
             state[save],sel[save],(np.abs(sb[0][save])<.5)]).astype('int8'),ring[save].astype('i4'))
    lost = state==2
    delta = f.loc[lost,['E','N']].to_numpy(float)-f.loc[lost,['pm_e','pm_n']].to_numpy(float)
    return data, panel, delta


def collapse(a):
    # Input [bins, K]. Output [bins, six nested cohorts, 3 states, 6 cumulative cuts].
    slab = a.reshape(-1,*SHAPE)
    allrows = np.concatenate([slab.sum(2),slab[:,:,1]],axis=0)
    layers = np.cumsum(allrows[:,::-1],axis=1)[:,::-1]
    table = np.concatenate(np.split(layers,2,axis=0),axis=1)
    return np.cumsum(table[:,:,:,::-1],axis=3)[:,:,:,::-1]


def describe(x):
    out = dict(n=len(x))
    if len(x)<10:
        return out
    rad=np.hypot(*x.T)
    med=np.median(x,axis=0)
    return dict(n=len(x),median=med.tolist(),mean=x.mean(axis=0).tolist(),
                nmad=(1.4826*np.median(np.abs(x-med),axis=0)).tolist(),
                p68=float(np.quantile(rad,.68)),p95=float(np.quantile(rad,.95)),
                n20=int((rad>20).sum()),frac20=float((rad>20).mean()),
                max_abs=float(np.max(abs(x))))


def summarize_held(panels):
    x,code,sky=[np.concatenate(q) for q in zip(*panels)]
    panels.clear()
    r = x[:,7]
    out={}
    for j,pop in enumerate(('all_held_non_spec','role_galaxy_clean_unseen')):
        base = code[:,j].astype(bool)
        sets = dict(all=base, low=base & (code[:,4]==1),high=base & (code[:,4]==0),
                    lt21=base & (r<21),r21=base & (r>=21)&(r<22),
                    r22=base & (r>=22)&(r<23),r23=base & (r>=23)&(r<23.5))
        sets.update({s: base & (code[:,2]==k) for k,s in enumerate(STATES)})
        sets.update({'step_'+s:base & (code[:,3]>=k) for k,s in enumerate(STEPS) if k})
        for label, mask in sets.items():
            a=x[mask]
            entry=dict(n=len(a))
            if len(a)>=10:
                rr=sky[mask]
                entry['occupied64']=int(np.count_nonzero(np.bincount(rr)))
                entry['J']=describe(a[:,:2])
                entry['T']=describe(a[:,2:4])
                u,v,ve,vn,en=a[:,2:7].T
                maha=(u*u*vn+v*v*ve-2.*u*v*en)/(ve*vn-en**2)
                entry['ellipse68_95']=[float((maha<=-2.*np.log1p(-p)).mean()) for p in (.68,.95)]
            out[pop+'/'+label]=entry
    return out


class Aggregates:
    def __init__(self,raster=False):
        self.raster=np.zeros(64800*400,np.uint16) if raster else None
        self.sky=np.zeros((49152,K),np.int64)
        self.ex=np.zeros((49152,4),np.int64)
        self.values={}
        self.panels=[]
        self.fallback=[]

    def add(self,extra):
        data,panel,delta=extra
        for name,(labels,m) in data.items():
            if name=='raster':
                self.raster[labels] |= m
            elif name=='sky':
                self.sky[labels]+=m
            elif name=='external':
                self.ex[labels]+=m
            else:
                for k,vec in zip(labels,m):
                    key=name,str(k)
                    if key not in self.values:self.values[key]=vec.copy()
                    else:self.values[key]+=vec
        if len(panel[0]): self.panels.append(panel)
        if len(delta): self.fallback.append(delta)

    def finish(self,out,counts):
        import healpy as hp
        sig={}
        if self.raster is not None:
            raster=out/'private_mask.npy'
            np.save(raster,self.raster,allow_pickle=False)
            sig['raster']=sha(raster)
        def write(df,name,skip,totals):
            raw=out/('private_'+name+'.csv.gz')
            df.to_csv(raw,index=False,compression={'method':'gzip','mtime':0})
            pub=out/(name+'.csv.gz')
            visible=df.loc[df[totals]>=10].copy()
            for col in df.columns[skip:]:
                x=visible[col]
                if (x<0).any():raise ValueError('negative counts')
                visible[col]=x.mask((x>0)&(x<10)).astype('Int64')
            visible.to_csv(pub,index=False,compression={'method':'gzip','mtime':0})
            sig[name]=sha(pub)
        labels=sorted(self.values)
        table=collapse(np.stack([self.values[k] for k in labels]))
        rows=[]
        for j,(axis,level) in enumerate(labels):
            for i,layer in enumerate(LAYERS[:6]):
                for k,state in enumerate(STATES):
                    if table[j,i,k,0]:
                        rows.append([axis,level,layer,state,*table[j,i,k]])
        write(pd.DataFrame(rows,columns=['axis','bin','layer','status',*STEPS]),'support',4,'n')
        sky=self.sky
        e=self.ex
        for ns in (64,32):
            if ns==32:
                parent=hp.ang2pix(32,*hp.pix2ang(64,np.arange(49152)))
                sky=np.zeros((12288,K),np.int64)
                e=np.zeros((12288,4),np.int64)
                np.add.at(sky,parent,self.sky)
                np.add.at(e,parent,self.ex)
            occ=sky.sum(axis=1)>0
            table=collapse(sky[occ])
            data=dict(cell=np.flatnonzero(occ))
            for j,layer in enumerate(LAYERS[:6]):
                for k,s in enumerate(STEPS):
                    data[s+'_'+layer]=table[:,j,:,k].sum(axis=1)
                data['part_'+layer]=table[:,j,1,0]
                data['none_'+layer]=table[:,j,2,0]
            for j,k in enumerate(('spec','fresh_point','held','strict_held')):
                data[k]=e[occ,j]
            check(data['n_A'].sum()==counts['n'] and data['n_stars'].sum()==counts['stars'],'sky total')
            counts['occupied'+str(ns)]=int(occ.sum())
            counts['sparse'+str(ns)]=int((data['n_A']<10).sum())
            counts['unvalidated_cells'+str(ns)]=int((data['fresh_point']==0).sum())
            counts['A_unvalidated_cells'+str(ns)]=int(data['n_A'][data['fresh_point']==0].sum())
            write(pd.DataFrame(data),'sky'+str(ns),1,'n_A')
        result=dict(galaxy=summarize_held(self.panels) if self.panels else {},
                    no_local_delta=describe(np.concatenate(self.fallback)) if self.fallback else {'n':0})
        p=out/'held.json'
        p.write_text(json.dumps(result,sort_keys=True,allow_nan=False,indent=2)+'\n')
        sig['held']=sha(p)
        return sig


def reduce_batch(f, labels, summarize=False, raster=False):
    """Replicate widescore_v227 selections, retaining every spec identity upstream."""
    f = f.reset_index(drop=True)
    check(f.physical_id.is_unique and f.physical_id.notna().all(), "bad batch identity")
    ix = labels.index.get_indexer(f.physical_id)
    for k in ["role", *FLAGS]:
        z = labels[k].to_numpy()[ix]
        z[ix < 0] = "other" if k == "role" else False
        if k in ("spec", "role"):
            check(np.array_equal(z, f["spec" if k == "spec" else "historical_role"]), "role disagreement")
        f[k] = z
    for k in "held sd6 pointlike competition reference_used holdout_reference".split():
        f[k] = f[k].fillna(k in ("competition", "reference_used", "holdout_reference")).astype(bool)
    check(not (f.held & f.role.eq("other")).any(), "unlabelled held source")
    check(np.array_equal(f.runs, f.sdss_runs), "scan count disagreement")
    check(f[["passes", "runs", "nights", "nfit"]].notna().all().all(), "missing support counts")
    check(np.isfinite(f[["pm_e", "pm_n", "E", "N", "ve", "vn", "en"]].to_numpy(float)).all(),
          "bad motion or variance")
    check(((f.ve > 0) & (f.vn > 0) & (f.ve * f.vn > f.en**2)).all(), "invalid covariance")
    check(f.layer_b.eq(f.passes.eq(127)).fillna(False).all(), "changed B membership")
    check(f.layer_c.eq(f.layer_b & f.r.ge(21) & f.r.lt(23)).fillna(False).all(), "changed C membership")
    state = pd.Categorical(f.status, categories=STATES).codes
    active = f.active_s + f.active_n
    check(np.array_equal(state, np.where(active == f.nfit, 0, np.where(active == 0, 2, 1))),
          "invalid local support state")
    f["old"] = f.seen25 | f.seen26
    f["good"] = f.status.eq("processed") & f.lever.le(.8)
    keep = ~f.competition & ~f.reference_used & ~f.trained & ~f.reserve
    f["clean_spec"] = f.spec & keep & f.role.isin(["test", "control", "galaxy", "dev"])
    f["fresh"] = f.clean_spec & f.role.eq("test") & ~f.old
    f["fresh_point"] = f.fresh & f.pointlike
    stars = f.pointlike & f.sd6 & f.star.astype(float).ge(.8) & ~(
        f.spec | f.competition | f.reference_used | f.holdout_reference | f.held)
    masks = (np.ones(len(f), bool), f.layer_b, f.layer_c, stars, stars & f.layer_b,
             stars & f.layer_c, f.spec, f.fresh_point)
    sb = [sin_b(f.ra_deg, f.dec_deg), sin_b(f.ra, f.dec)]
    # First dimension J (frozen position, main), T (queried position, sensitivity).
    cube = np.zeros((2, len(LAYERS), 2, len(STATES)), dtype=np.int64)
    for k, lat in enumerate(sb):
        code = 3 * (np.abs(lat) >= .5) + state
        for j, mask in enumerate(masks):
            cube[k, j] = np.bincount(code[np.asarray(mask, bool)], minlength=6).reshape(2, 3)
    q = f.loc[f.spec].copy()
    for pos, lat in zip(("J", "T"), sb):
        q["b_" + pos + "_deg"] = np.degrees(np.arcsin(np.clip(lat[f.spec.to_numpy(bool)], -1, 1)))
    for col in TEXT:
        q[col] = q[col].astype("string")
    counts = Counter(n=len(f), b=int(f.layer_b.sum()), c=int(f.layer_c.sum()),
                     visits=int(f.nfit.sum()), single=int(f.runs.eq(1).sum()),
                     stars=int(stars.sum()), stars_B=int((stars & f.layer_b).sum()),
                     n_qso=len(q), clean_spec=int(q.clean_spec.sum()), fresh=int(q.fresh.sum()),
                     fresh_point=int(q.fresh_point.sum()),
                     nights_changed=int(f.nights.ne(f.nsc_nights).sum()),
                     latitude_bin_changes=int(np.sum((np.abs(sb[0]) >= .5) != (np.abs(sb[1]) >= .5))))
    for lo in (21, 22):
        counts["fresh_point_" + str(lo)] = int((q.fresh_point & q.r.ge(lo) & q.r.lt(lo + 1)).sum())
    roles = Counter(q.role.tolist())
    result = (cube, counts, roles, pa.Table.from_pandas(q[SCHEMA.names], schema=SCHEMA,
                                                       preserve_index=False, nthreads=1))
    if summarize:
        return (*result, array_summary(f, stars, sb, state, keep, counts, raster))
    return result


def parts(cat, names, labels, workers, batch_size, keys, raster=False):
    """A bounded number of signed partitions in flight, deterministic output order."""
    def one(name):
        chunks = []
        count, roles = Counter(), Counter()
        cube = np.zeros((2, len(LAYERS), 2, 3), np.int64)
        for f in cat.iter_parts(partitions=[name], columns=READ, batch_size=batch_size):
            ids = keys(f.physical_id)
            mat, delta, role, rows, extra = reduce_batch(f, labels, True, raster)
            cube += mat
            count.update(delta)
            roles.update(role)
            chunks.append((ids, rows, extra))
        record = cat.records[name]
        for field in ("n", "b", "c"):
            check(count[field] == int(record[field]), "part census differs for " + name)
        check(cube[0, 0].sum(0).tolist() == [record["states"].get(s, 0) for s in STATES],
              "part status differs for " + name)
        return chunks, cube, count, roles

    with ThreadPoolExecutor(max_workers=workers) as pool:
        pending = deque()
        for name in names:
            pending.append(pool.submit(one, name))
            if len(pending) == workers:
                yield pending.popleft().result()
        while pending:
            yield pending.popleft().result()


def write_census(path, cube):
    with path.open("x", encoding="utf-8", newline="") as fp:
        writer = csv.writer(fp)
        writer.writerow(["position", "layer", "abs_b_deg", *STATES, "total"])
        for k, pos in enumerate(("J", "T")):
            for j, layer in enumerate(LAYERS):
                for label, row in zip(("<30", ">=30", "all"), [*cube[k, j], cube[k, j].sum(0)]):
                    writer.writerow([pos, layer, label, *row, row.sum()])


def run(args):
    from deep_pm.catalogue_v227 import Catalogue
    from deep_pm.widescore_v227 import _roles, _keys, _unique

    import healpy as hp
    started = time.monotonic()
    entry = args.entry.resolve(strict=True)
    out = args.out.resolve()
    check(entry.parent not in out.parents and not out.exists(), "choose a new output outside v2.27")
    cat = Catalogue(entry)
    check(cat.signature == RELEASE and cat.meta["n"] == FLOW["n"] and len(cat.records) == 2266,
          "unexpected v2.27 release")
    names = sorted(cat.records)
    if args.pilot:
        check(1 <= args.pilot < len(names), "pilot must select fewer than all partitions")
        names = names[:args.pilot]
    labels, fingerprints = _roles(args.roles_root or entry.parent.parent)
    size = sum(int(cat.records[k]["n"]) for k in names)
    print("partitions", len(names), "rows", size, "packed ID bytes", size * 32, flush=True)
    ids = np.empty(size, dtype="V32")
    counts, roles = Counter(), Counter()
    cube = np.zeros((2, len(LAYERS), 2, 3), np.int64)
    out.mkdir(mode=0o700, parents=True, exist_ok=False)
    path = out / "qso.parquet"
    offset = 0
    agg = Aggregates(args.raster)
    with pq.ParquetWriter(path, SCHEMA, compression="zstd") as writer:
        for i, (chunks, mat, delta, by_role) in enumerate(
                parts(cat, names, labels, args.workers, args.batch_size, _keys, args.raster), 1):
            counts.update(delta)
            roles.update(by_role)
            cube += mat
            for key, tab, extra in chunks:
                agg.add(extra)
                ids[offset:offset + len(key)] = key
                offset += len(key)
                if len(tab):
                    writer.write_table(tab)
            if i % 50 == 0 or i in (1, 3, 10, len(names)):
                print(i, "parts", offset, "rows", round(time.monotonic() - started, 1), "s", flush=True)
    check(offset == size == counts["n"], "part coverage mismatch")
    _unique(ids)
    del ids, labels
    check(Catalogue(entry).signature == RELEASE, "entry changed during readout")
    check(np.array_equal(cube[0].sum(1), cube[1].sum(1)), "position totals differ")
    check(sum(roles.values()) == pq.ParquetFile(path).metadata.num_rows == counts["n_qso"],
          "output QSO count mismatch")
    if not args.pilot:
        for k, v in FLOW.items():
            check(counts[k] == v, "full census differs: " + k + "=" + str(counts[k]))
        check(roles == Counter(ROLES), "full role census differs")
        check(np.array_equal(cube[0, :3].sum(1), ABC), "full state census differs")
    discrepancies = {} if args.pilot else {key: [expected, counts[key]]
                     for key,expected in ADDITIONAL_CHECKS.items() if counts[key]!=expected}
    sig=agg.finish(out,counts)
    sky = out / "latitude.csv"
    write_census(sky, cube)
    result = dict(passed=True, pilot=bool(args.pilot), release=RELEASE, role_hashes=fingerprints,
                  n_parts=len(names), ordered_parts_sha256=hashlib.sha256("\n".join(names).encode()).hexdigest(),
                  qso_sha256=sha(path), n_qso=counts["n_qso"], roles=dict(roles), counts=dict(counts),
                  latitude_sha256=sha(sky), icrs_pole=POLE, main_position="J2015.5 frozen J",
                  cross_partition_unique=True, script_sha256=sha(Path(__file__)),
                  additional_discrepancies=discrepancies, aux_sha256=sig, steps=STEPS, lower_edges=EDGES, columns=SCHEMA.names, elapsed_seconds=time.monotonic() - started)
    with (out / "checks.json").open("x", encoding="utf-8") as fp:
        json.dump(result, fp, indent=2, sort_keys=True, allow_nan=False)
        fp.write("\n")
    print(json.dumps(result, sort_keys=True))


def self_test():
    """Six synthetic rows. Exercises role selection, high/low b and private serialization in memory."""
    n = 6
    f = pd.DataFrame({name: [False if name in BOOL else 1] * n for name in READ})
    f["physical_id"] = ["%064x" % i for i in range(n)]
    f["partition"] = "synthetic"
    f["historical_role"] = ["test", "test", "excluded", "control", "other", "other"]
    f["spec"] = [True] * 4 + [False] * 2
    f["r"] = [21., 22., 20., 23., 22., 23.]
    f["passes"] = [127, 127, 0, 127, 127, 0]
    f["layer_b"] = f.passes.eq(127)
    f["layer_c"] = f.layer_b & f.r.ge(21) & f.r.lt(23)
    f["pointlike"] = f["sd6"] = True
    f["status"] = list(STATES) * 2
    f["active_n"] = f["active_s"] = [2, 1, 0] * 2
    f["nfit"] = 4
    f["en"] = 0.
    f["ra_deg"] = f["ra"] = [192.85948, 266.4051] * 3
    f["dec_deg"] = f["dec"] = [27.12825, -28.936175] * 3
    labels = f.loc[f.spec, ["physical_id", "spec", "historical_role"]].set_index("physical_id")
    labels = labels.rename(columns={"historical_role": "role"})
    for flag in FLAGS[1:]:
        labels[flag] = False
    labels.iloc[1, labels.columns.get_loc("seen26")] = True
    labels.iloc[3, labels.columns.get_loc("reserve")] = True
    cube, counts, roles, q = reduce_batch(f, labels)
    check(counts["stars"] == 2 and counts["clean_spec"] == 2 and counts["fresh_point"] == 1,
          "synthetic selections")
    check(cube[0, 0].tolist() == [[1, 1, 1], [1, 1, 1]] and cube[0, 3].sum() == 2,
          "synthetic latitude counts")
    check(roles == Counter(test=2, excluded=1, control=1) and len(q) == 4, "synthetic role counts")
    import tempfile
    agg=Aggregates()
    pixels,values=fine_masks(f.assign(fresh_point=False),np.arange(6)<2,np.array([0,1,2]*2),step(f),np.zeros(6,bool))
    check(len(pixels)==2 and all(values & 1) and all(values & (1<<6)),'fine mask union')
    z,cnt,roles,tab,extra=reduce_batch(f,labels,True)
    agg.add(extra)
    with tempfile.TemporaryDirectory() as tmp:
        sig=agg.finish(Path(tmp),cnt)
        sky=pd.read_csv(Path(tmp)/'private_sky64.csv.gz')
        check(sky.n_A.sum()==6 and sky.n_stars.sum()==2 and sky.n_B.sum()==4,
              'synthetic map and cuts')
        check(sky.full_B.sum()==2 and sky.none_A.sum()==2, 'synthetic support')
    sink = pa.BufferOutputStream()
    pq.write_table(q, sink, compression="zstd")
    check(pq.ParquetFile(pa.BufferReader(sink.getvalue())).read().equals(q), "Parquet roundtrip")
    print(json.dumps(dict(passed=True, synthetic=True, roles=dict(roles), counts=dict(counts))))


if __name__ == "__main__":
    os.umask(0o077)
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--entry", type=Path)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--roles-root", type=Path)
    ap.add_argument("--pilot", type=int, default=None, metavar="PARTITIONS")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--batch-size", type=int, default=65536)
    ap.add_argument("--raster",action="store_true",help="Emit private 0.05 degree bit mask for v228_area.py")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("run without Python optimization to preserve upstream release assertions")
    if args.self_test:
        self_test()
    elif not args.entry or not args.out:
        ap.error("--entry and --out required for catalogue readout")
    elif not (1 <= args.workers <= 16 and 1 <= args.batch_size <= 262144):
        ap.error("workers must be 1–16 and batch-size 1–262144")
    elif args.pilot is not None and args.pilot < 1:
        ap.error("--pilot requires a positive count")
    else:
        run(args)

