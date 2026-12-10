"""Synchronize a residual colour fit with the stored C0 reference resamples."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.sparse import csr_matrix, hstack
from scipy.sparse.linalg import lsmr

from .io import digest
from .reference_visits_v26 import read
from .sdss_colour_cov_v26 import measured_colours, source_colour_draws


def input_draws(frame, graph, archive, zenith, *, stored_deltas=False):
    """Physical source multipliers match full_reference_solver's RNG sequence."""
    refs = pd.Index(sorted(frame.reference.unique()))
    ref_id = refs.get_indexer(frame.reference)
    root = graph.parent
    binding = read(root/"private_solution_binding.json")
    index = root/"private_reference_index.parquet"
    numeric=read(root/"private_numeric_binding.json")
    if digest(index)!=numeric["files"][index.name] or binding["bootstrap_draws"]!=48:
        raise ValueError("Unbound global reference bootstrap index")
    with duckdb.connect() as db:
        selected=pd.DataFrame({"reference":refs})
        db.register("wanted",selected)
        keep=db.execute("SELECT reference,rid FROM read_parquet(?) SEMI JOIN wanted USING(reference)",
                        [str(index)]).fetchdf().set_index("reference")
    indices=keep.rid.reindex(refs)
    active=indices.notna().to_numpy()
    count=pq.ParquetFile(index).metadata.num_rows
    replicates=binding["bootstrap_draws"]
    weights=np.ones((replicates,len(refs)))
    rng=np.random.default_rng(binding["seed"])
    fresh=np.random.default_rng(190426)
    for d in range(replicates):
        weights[d,active]=rng.exponential(size=count)[indices[active].astype(int).to_numpy()]
        weights[d,~active]=fresh.exponential(size=(~active).sum())
    # Include train-time colour covariances for the same physical object.
    obs=frame.loc[frame.survey.eq("SDSS"),["detection_id","reference"]]
    photo=measured_colours(obs.detection_id,archive)
    observed=obs.merge(photo,on="detection_id",how="inner",validate="many_to_one")
    colour=np.zeros((replicates,len(refs),2))
    known=np.zeros(len(refs),bool)
    for ref,part in observed.groupby("reference",sort=False):
        seed=int.from_bytes(sha256(("v26-train:"+str(ref)).encode()).digest()[:8],"big")
        result=source_colour_draws(part,np.random.default_rng(seed),replicates)
        if result is not None:
            k=refs.get_loc(ref)
            central,draws=result
            known[k]=True
            colour[:,k]=draws-central
    with np.load(graph,allow_pickle=False) as data:
        graph_id=pd.Index(data["names"].astype(str)).get_indexer(frame["group"])
        if min(graph_id)<0:
            raise ValueError("Unregistered calibration group")
        # Keep only the required physical groups before building the RHS.
        selected,indexed=np.unique(graph_id, return_inverse=True)
        samples=data["draws"][selected]
        point=data["position"][selected]
    return dict(ref=ref_id,weights=weights,colour=colour,known=known,original_active=active,
                early=frame.survey.eq("SDSS").to_numpy(),index=indexed,
                original=samples if stored_deltas else samples-point[:,None,:],zenith=zenith,replicates=replicates)


def refit_draws(nuisance, color, y, white, typed, enabled, null_weight, alt_weight,
                null_point, alt_point, num_refs, samples):
    """Solve each frozen-IRLS bootstrap, including C0/group/slope correlations."""
    xnull=nuisance
    which=np.flatnonzero(enabled)
    row_idx=(2*which[:,None]+np.arange(2)).ravel()
    col_idx=np.repeat(typed[which],2)
    whitened=np.einsum("nij,nj->ni",white,samples["zenith"])
    ref=samples["ref"]
    def solve(X,y,w,point):
        # Work in increments around the fitted state; retain its chart gauge.
        scale=np.repeat(np.sqrt(w),2)
        A=X.multiply(scale[:,None]).tocsr()
        norm=np.sqrt(np.asarray(A.power(2).sum(axis=0)).ravel())
        norm[norm==0]=1
        out=lsmr(A.multiply(1/norm).tocsr(),(y-X@point)*scale,
                 atol=2e-7,btol=2e-7,maxiter=1800)
        if out[1] not in (0,1,2,4,5):
            raise ValueError("Joint colour uncertainty solve did not converge")
        return out[0]/norm
    dim=xnull.shape[1]
    def calculate(d):
        # Sign follows calibrated position = raw position - group zero.
        delta=samples["original"][:,d,:][samples["index"]]
        target=y-np.einsum("nij,nj->ni",white,delta).ravel()
        dc=samples["colour"][d,ref,np.where(samples["early"],0,1)]
        extra=csr_matrix(((whitened[which]*dc[which,None]).ravel(),(row_idx,col_idx)),
                         shape=color.shape)
        alt=hstack([xnull,color+extra],format="csr")
        mult=samples["weights"][d,ref]
        n=solve(xnull,target,null_weight*mult,null_point)
        a=solve(alt,target,alt_weight*mult,alt_point)
        return n[2*num_refs:].reshape(-1,2),a[2*num_refs:dim].reshape(-1,2),a[dim:]
    # Limit simultaneous sparse matrices and factorizations on shared nodes.
    with ThreadPoolExecutor(max_workers=3) as pool:
        out=list(pool.map(calculate,range(samples["replicates"])))
    info=dict(training_references=len(samples["known"]),colour_covariance_count=int(samples["known"].sum()),
              synchronized_C0_references=int(samples["original_active"].sum()))
    return [np.stack(v) for v in zip(*out)],info
