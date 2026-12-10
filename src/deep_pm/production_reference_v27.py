"""Resume the accepted complete reference solution and its synchronized draw ranges."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
import os
from pathlib import Path
from time import monotonic
import weakref

import numpy as np

from . import full_reference_run as native_output
from . import full_reference_solver as native
from . import ordered_reference_product as ordered
from .io import digest,save_json
from .reference_visits_v26 import read
from .zero_point import read_checkpoint


class OrderedProduct:
    def __init__(self, threads):
        self.threads=threads
        self.original=native.schur_product
        self.index=None
        self.current=None
        self.timing=[]

    def __call__(self,ptr,groups,weights,ai,boot,z,ng):
        if self.index is None:
            self.index=ordered.group_rows(ptr,groups,ng)
            self.cuts=ordered.group_cuts(self.index[0],self.threads)
        offset, rows, sources=self.index
        if self.current is None or self.current() is not weights:
            self.weight=ordered.group_weights(rows,weights)
            self.current=weakref.ref(weights)
            if not self.timing:
                vector=np.random.default_rng(5637434).normal(size=z.shape)
                args=(ptr,groups,weights,ai,boot,vector)
                ordered.product(*args,offset,sources,self.weight,self.cuts)
                t=monotonic()
                ref=self.original(*args,ng)
                u=monotonic()
                candidate=ordered.product(*args,offset,sources,self.weight,self.cuts)
                if ref.tobytes()!=candidate.tobytes():
                    raise ValueError("Ordered product changed the native physical summation")
                self.timing.extend([u-t,monotonic()-u])
        return ordered.product(ptr,groups,weights,ai,boot,z,offset,sources,self.weight,self.cuts)


def inputs(root, component):
    folder=root/"reference"/f"component-{component:04d}"
    meta=folder/"private_numeric_binding.json"
    bind=read(meta)
    if any(digest(folder/n)!=s for n,s in bind["files"].items()):
        raise ValueError("Changed complete numeric reference export")
    files=[np.load(folder/(key+".npy"),mmap_mode="r",allow_pickle=False)
           for key in ("ptr","groups","precision","values","names")]
    check=folder/"checkpoints"
    check.mkdir(exist_ok=True)
    ticket=dict(numeric_sha256=digest(meta),implementation_sha256=digest(Path(native_output.__file__)),
                solver_sha256=digest(Path(native.__file__)),bootstrap_draws=48,seed=45116+component,
                final_IRLS="6updates then finalsolve",bootstrap_IRLS="frozen final",native_application_se_mas=12)
    path=folder/"private_solution_binding.json"
    if path.exists():
        if read(path)!=ticket:
            raise ValueError("Changed corrected reference solution")
    else:
        save_json(path,ticket)
    return folder,check,ticket,files


def point(root, component, threads):
    from numba import set_num_threads
    set_num_threads(threads)
    folder,check,ticket,files=inputs(root,component)
    op=OrderedProduct(threads)
    before=native.schur_product
    try:
        native.schur_product=op
        native.fit_component(*files,draws=1,seed=ticket["seed"],checkpoint=check)
    finally:
        native.schur_product=before
    save_json(folder/"private_point_receipt.json",dict(numeric=ticket["numeric_sha256"],
              robust=(check/"robust.sha256").read_text().strip(),draw_zero=digest(check/"draw-000.npz"),
              operator=digest(Path(ordered.__file__)),operator_timing=op.timing,slurm_job=os.environ["SLURM_JOB_ID"]))


def draw_range(root, component, start, stop, workers):
    folder,check,ticket,files=inputs(root,component)
    p=read(folder/"private_point_receipt.json")
    saved=read_checkpoint(check/"robust.npz")
    if saved is None or p["robust"]!=(check/"robust.sha256").read_text().strip():
        raise ValueError("Missing frozen robust solution")
    ptr,groups,precision,values,names=files
    rng=np.random.default_rng(ticket["seed"])
    tasks=[]
    for k in range(stop):
        path=check/f"draw-{k:03d}.npz"
        if k>=start and read_checkpoint(path) is None:
            tasks.append((k,rng.bit_generator.state,path))
        rng.exponential(size=len(ptr)-1)
    if tasks:
        problem=native.SchurProblem(ptr,groups,precision,values,saved["weight"],len(names))
        # Use the validated serial native kernel inside this worker pool. The
        # parent has not initialized a Numba parallel region before forking.
        with ProcessPoolExecutor(max_workers=min(len(tasks),workers),mp_context=get_context("fork"),
                                 initializer=native._init_draw_worker,initargs=(problem,saved["point"])) as p:
            for _ in p.map(native._parallel_draw,tasks):
                pass
    signatures={}
    for k in range(start,stop):
        path=check/f"draw-{k:03d}.npz"
        if read_checkpoint(path) is None:
            raise ValueError("Missing synchronized draw")
        signatures[path.name]=digest(path)
    save_json(folder/f"private_draw_{start}_{stop}.json",
              dict(point=digest(folder/"private_point_receipt.json"), draws=signatures,
                   slurm_job=os.environ["SLURM_JOB_ID"]))


def small_manifest(base, write=False):
    work=base/"v2.7"
    root=work/"main-production"
    dcr=root/"dcr_decision.json"
    short=read(work/"public/v27_small_component_rebuild_summary.json")
    if read(dcr)["adopted"]!="base":
        raise ValueError("The small-reference path needs the adopted base model")
    trials=work/"reference-cost"
    result=[]
    for small in short["solved"]:
        folder=trials/"reference"/f"component-{small['component']:04d}"
        summary=folder/"v22_reference_component_summary.json"
        if digest(summary)!=small["receipt"]:
            raise ValueError("Changed native-repair small component")
        result.append(dict(origin_component=small["previous_component"],component=small["component"],
                           folder=str(folder.relative_to(base)),solution=digest(summary)))
    for r in result:
        folder=base/r["folder"]
        proof=read(folder/"v22_reference_component_summary.json")
        r["graph"]=proof["graph_sha256"]
    if write:
        save_json(root/"small_reference.json",dict(components=result,decision=digest(dcr)))
    return result


def finalize(base):
    work=base/"v2.7"
    root=work/"main-production"
    dcr=root/"dcr_decision.json"
    selected=read(dcr)
    if selected["adopted"]!="base":
        raise ValueError("A production base solve needs the signed DC-free adopted model")
    graph=read(root/"graph/v22_global_graph_summary.json")
    trials=work/"reference-cost"
    short=read(work/"public/v27_small_component_rebuild_summary.json")
    result=[]
    for component in graph["components"]:
        if component["status"]!="ready":
            continue
        i=component["component"]
        folder,check,_,_=inputs(root,i)
        if not all(read_checkpoint(check/f"draw-{k:03d}.npz") is not None for k in range(48)):
            raise ValueError("Full synchronized draws are required before adoption")
        output=folder/"v22_reference_component_summary.json"
        if not output.exists():
            native_output.solve(root,i)
        result.append(dict(origin_component=component["previous_component"],component=i,
                           folder=str(folder.relative_to(base)), solution=digest(output)))
    result.extend(small_manifest(base))
    names=set()
    for r in result:
        folder=base/r["folder"]
        proof=read(folder/"v22_reference_component_summary.json")
        path=folder/"private_c0_unfiltered.npz"
        if digest(path)!=proof["graph_sha256"]:
            raise ValueError("Changed adopted correction")
        with np.load(path,allow_pickle=False) as a:
            groups=set(a["names"])
        if names.intersection(groups):
            raise ValueError("A physical observation group received two reference solutions")
        names.update(groups)
        r["graph"]=proof["graph_sha256"]
    save_json(root/"adopted_reference.json",dict(components=result,groups=len(names),decision=digest(dcr),
                     convention="ICRS axis floor 50mas once; synchronized native source bootstrap; one solution per physical group"))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use NERSC Slurm")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("phase",choices=["point","draw","finalize","small"])
    p.add_argument("--component",type=int,default=0)
    p.add_argument("--workers",type=int,default=8)
    p.add_argument("--start",type=int,default=0)
    p.add_argument("--stop",type=int,default=48)
    a=p.parse_args()
    root=Path(os.environ["PSCRATCH"])/"deep-proper-motion"
    if a.phase=="small":
        small_manifest(root,write=True)
    elif a.phase=="finalize":
        finalize(root)
    elif a.phase=="point":
        point(root/"v2.7/main-production",a.component,a.workers)
    else:
        draw_range(root/"v2.7/main-production",a.component,a.start,a.stop,a.workers)
