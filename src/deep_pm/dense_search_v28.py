"""Parallelize the remaining dense acquisitions without changing the motion kernel."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import os
from pathlib import Path
from time import monotonic

import pandas as pd
from . import search_motion_v28 as kernel
from .io import digest,read_summary,save_json


def split_bytes(path,folder,per_part):
    """Keep the exact header and native bytes, in the original record order."""
    folder.mkdir(parents=True,exist_ok=True)
    parts=[]
    total=sha256()
    out=None
    with path.open("rb") as src:
        header=src.readline()
        total.update(header)
        try:
            while True:
                buf=src.readlines(8*1024**2)
                if not buf: break
                k=0
                while k<len(buf):
                    if out is None:
                        target=folder/("%05d.csv"%len(parts))
                        out=target.with_suffix(".part").open("wb")
                        out.write(header)
                        h=sha256(header)
                        rows=0
                        quotes=0
                    n=min(per_part-rows,len(buf)-k)
                    block=b"".join(buf[k:k+n])
                    out.write(block)
                    h.update(block)
                    total.update(block)
                    quotes+=block.count(b'"')
                    rows+=n
                    k+=n
                    if rows==per_part:
                        if quotes%2: raise ValueError("Range crosses a quoted multiline field")
                        out.close()
                        out=None
                        target.with_suffix(".part").replace(target)
                        parts.append(dict(file=target.name,sha=h.hexdigest(),lines=rows))
            if out is not None:
                if quotes%2: raise ValueError("Incomplete quoted input")
                out.close()
                target.with_suffix(".part").replace(target)
                parts.append(dict(file=target.name,sha=h.hexdigest(),lines=rows))
        finally:
            if out is not None: out.close()
    return total.hexdigest(),parts


def prepare(task):
    e,folder,chunk=task
    directory=folder/e["core"]
    receipt=Path(e["source"])/"run_manifest.json"
    if digest(receipt)!=e["source_receipt_sha256"]: raise ValueError("Wrong dense origin")
    mapping={k:v for stages in read_summary(receipt)["stages"].values() if stages[-1]["state"]=="completed"
             for k,v in stages[-1]["outputs"].items()}
    path=receipt.parent/"detections.csv"
    mark=directory/"chunks.json"
    if mark.exists():
        rec=read_summary(mark)
        if rec["source"]!=mapping["detections.csv"] or rec["chunk"]!=chunk: raise ValueError("Changed dense input")
        chunks=rec["chunks"]
    else:
        data_sha,chunks=split_bytes(path,directory/"csv",chunk)
        if mapping["detections.csv"]!=data_sha: raise ValueError("Whole acquisition SHA fails")
        save_json(mark,dict(source=data_sha,chunk=chunk,chunks=chunks))
    return [dict(e,_fragment=str(directory/"csv"/c["file"]),_fragment_sha=c["sha"],
                 _fragment_index=Path(c["file"]).stem,_output_dir=str(directory/"edges")) for c in chunks]


def combine(base,stage,e,elapsed,crosscheck=False):
    folder=stage/e["core"]
    details=read_summary(folder/"chunks.json")
    parts=[]
    counts=Counter()
    bindings=[]
    for c in details["chunks"]:
        p=folder/"edges"/(Path(c["file"]).stem+".parquet")
        r=read_summary(p.with_suffix(".json"))
        if digest(p)!=r["sha"] or r["binding"]["fragment"]!=c["sha"]:
            raise ValueError("Fragment evidence changed")
        if r["rows"]: parts.append(pd.read_parquet(p))
        for key,value in r["counts"].items():
            if key in ("ground_in_corridor_box","gaia_catalog_available"):
                if key in counts and counts[key]!=value: raise ValueError("Seed denominator differs")
                counts[key]=value
            else: counts[key]+=value
        bindings.append(r)
    if sum(c["lines"] for c in details["chunks"])!=counts["detections"]:
        raise ValueError("Dense origin does not close record count")
    result=pd.concat(parts,ignore_index=True) if parts else pd.DataFrame(columns=kernel.FIELDS+["seed","route","trial","chi2_pred"])
    dest=base/"v2.8/search"/(e["core"]+".parquet")
    marker=dest.with_suffix(".json")
    if crosscheck or marker.exists():
        if digest(dest)!=read_summary(marker)["sha"]: raise ValueError("Comparator changed")
        def ordered(d):
            return d.sort_values(["seed","trial","detection_id","chi2_pred"]).reset_index(drop=True)
        pd.testing.assert_frame_equal(ordered(pd.read_parquet(dest)),ordered(result),check_dtype=False,check_exact=True)
        return len(result)
    tmp=dest.with_suffix(".dense-part")
    result.to_parquet(tmp,index=False,compression="zstd")
    tmp.replace(dest)
    signature=dict(bindings[0]["binding"])
    del signature["fragment"],signature["index"]
    save_json(marker,dict(binding=signature,sha=digest(dest),rows=len(result),counts=dict(counts),
              input_bytes=(Path(e["source"])/"detections.csv").stat().st_size,elapsed=elapsed,
              fragment_ledger=digest(folder/"chunks.json"),range_implementation=digest(Path(__file__))))
    return len(result)


def run(b,workers):
    w=b/"v2.8"
    registry=read_summary(b/"v2.4/joint/registration/private_full_coordinate_plan.json")["cores"]
    missing=[e for e in registry if not (w/"search"/(e["core"]+".json")).exists()]
    if len(missing)>12: raise ValueError("Dense-tail continuation requires completed ordinary origins")
    if not missing: return
    # Validate a multi-range replay on one completed nonempty real acquisition.
    candidates=[e for e in registry if (w/"search"/(e["core"]+".json")).is_file()]
    pilot=next(e for e in candidates if 12*2**20<(Path(e["source"])/"detections.csv").stat().st_size<64*2**20
               and read_summary(w/"search"/(e["core"]+".json"))["rows"]>0)
    stage=w/"dense-tail"
    start=monotonic()
    kernel.initialize(b)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        pilot_parts=prepare((pilot,stage/"validation",7500))
        if len(pilot_parts)<2: raise ValueError("Comparator must cross a byte range")
        list(pool.map(kernel.search,pilot_parts))
        n=combine(b,stage/"validation",pilot,monotonic()-start,True)
        print("Verified split/unsplit real trajectory evidence:",n,flush=True)
        frames=list(pool.map(prepare,[(e,stage,120000) for e in missing]))
        # Round robin among origins so their costs are shared across the node.
        jobs=[f[i] for i in range(max(map(len,frames))) for f in frames if i<len(f)]
        for i,_ in enumerate(pool.map(kernel.search,jobs)):
            if i%50==0: print("Dense range",i+1,"of",len(jobs),flush=True)
    for e in missing:
        n=combine(b,stage,e,monotonic()-start)
        print("Closed dense acquisition",e["core"],n,flush=True)
    reclaimed=0
    for folder in [stage/"validation"/pilot["core"]]+[stage/e["core"] for e in missing]:
        for chunk in read_summary(folder/"chunks.json")["chunks"]:
            temp=folder/"csv"/chunk["file"]
            if digest(temp)!=chunk["sha"]: raise ValueError("Temporary range differs from its signed ledger")
            reclaimed+=temp.stat().st_blocks*512
            temp.unlink()
    save_json(stage/"receipt.json",dict(recovered_origins=len(missing),pilot_edges=n if not missing else read_summary(
              w/"search"/(pilot["core"]+".json"))["rows"],temporary_allocated_bytes_reclaimed=reclaimed))


if __name__=="__main__":
    if not os.environ.get("SLURM_JOB_ID"): raise SystemExit("Use NERSC Slurm")
    p=argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=36)
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",p.parse_args().workers)
