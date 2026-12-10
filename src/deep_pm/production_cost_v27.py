"""Report the measured remaining workload in units of the retained production waves."""
import os
from pathlib import Path
from time import monotonic

import numpy as np

from .continuous_summary import area
from .io import digest,save_json
from .reference_visits_v26 import read


def classify(entry,bytes_):
    ra=np.mean(entry["spec"]["ra"])%360
    dec=np.mean(entry["spec"]["dec"])
    if abs(dec)<1.12 and (ra<50 or ra>310):
        return "S82"
    return "sparse" if bytes_<60e6 else "ordinary" if bytes_<200e6 else "dense"


def run(base,scope="ready"):
    start=monotonic()
    w=base/"v2.7/main-production"
    plan=read(base/"v2.4/joint/registration/private_full_coordinate_plan.json")["cores"]
    staging=w/"origins"
    groups={}
    for e in plan:
        size=(Path(e["source"])/"detections.csv").stat().st_size
        g=groups.setdefault(classify(e,size),dict(total=0,retained=0,bytes=0,measured_bytes=0,cpusec=0.,output_bytes=0,
                                                  retained_sqdeg=0.,sum_wall=0.,peak_rss_mib=0.,source_rows=0,
                                                  file_io=dict(rchar=0,read_bytes=0,write_bytes=0)))
        g["total"]+=1
        g["bytes"]+=size
        m=staging/(e["core"]+".json")
        if m.exists():
            r=read(m)
            if size!=r["source_bytes"]:
                raise ValueError("Retained origin no longer has the same input volume")
            g["retained"]+=1
            g["measured_bytes"]+=size
            g["cpusec"]+=r["cpu_seconds"]
            g["sum_wall"]+=r["seconds"]
            g["output_bytes"]+=r["output_bytes"]
            g["source_rows"]+=r["records"]
            g["retained_sqdeg"]+=area(e["spec"])
            g["peak_rss_mib"]=max(g["peak_rss_mib"], r["peak_rss_mib"])
            for k in g["file_io"]:
                g["file_io"][k]+=r["io"].get(k,0)
    c=read(w/("closure-ready-origins" if scope=="ready" else "closure")/"receipt.json")
    report=base/"v2.7/public"
    fp=report/f"v27_production_area_{scope}_summary.json"
    sc=report/f"v27_production_science_{scope}_summary.json"
    base_fit=read(report/"v27_production_first_partitions_summary.json")
    speed=base_fit["cpu_seconds"]/base_fit["wall_seconds"]
    estimated=0.
    bytes_out=0.
    unknown=[]
    for kind,g in groups.items():
        g["remaining"]=g["total"]-g["retained"]
        g["remaining_bytes"]=g["bytes"]-g["measured_bytes"]
        if not g["measured_bytes"] or speed<=0:
            unknown.append(kind)
            continue
        g["projected_remaining_cpuseconds"]=g["remaining_bytes"]*g["cpusec"]/g["measured_bytes"]
        g["projected_remaining_bytes_out"]=g["remaining_bytes"]*g["output_bytes"]/g["measured_bytes"]
        estimated+=g["projected_remaining_cpuseconds"]/speed/3600
        bytes_out+=g["projected_remaining_bytes_out"]
    save_json(report/"v27_production_capacity_summary.json",dict(strata=groups,measured_effective_cpus=speed,
              projected_source_node_hours_at_benchmark_rate=None if unknown else estimated,
              projected_remaining_source_bytes_at_benchmark_rate=None if unknown else bytes_out,
              unmeasured_strata=unknown, actual_retained_closure=c["summary"],area_seconds=read(fp)["seconds"] if fp.exists() else None,
              readout_seconds=read(sc)["elapsed_seconds"] if sc.exists() else None,
              area_sha=digest(fp) if fp.exists() else None,science_sha=digest(sc) if sc.exists() else None,
              elapsed_seconds=monotonic()-start,
              scope="Real signed origin throughput, stratified by input volume and prior S82 coverage. "
                    "Source fit is forecast separate from whole-footprint reference, identity closure and final readout. "
                    "Small closure/readout timings include their actual fixed scanning costs; no extrapolated science counts."))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use NERSC Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
