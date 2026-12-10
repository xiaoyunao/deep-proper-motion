"""Report the measured remaining workload in units of the retained production waves."""
import os
from pathlib import Path
import subprocess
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


def sustained_rates(public):
    waves={}
    for path in sorted(public.glob("v27_production_origins_*_summary.json")):
        r=read(path)
        if "parent_allocation" in r:
            waves.setdefault(r["parent_allocation"],[]).append(r)
    waves={job:r for job,r in waves.items() if sum(b["fresh_origins"] for b in r)>=30}
    if not waves:
        return []
    command=["sacct","-nPX","-j",",".join(waves),"-o","JobIDRaw,State,ElapsedRaw,AllocTRES"]
    account=subprocess.run(command,text=True,capture_output=True,check=True).stdout.splitlines()
    rates=[]
    for line in account:
        job,state,elapsed,written,*_=line.split("|")
        if job not in waves or state not in ("COMPLETED","FAILED"):
            continue
        resources=dict(kv.split("=",1) for kv in written.split(","))
        hours=int(elapsed)*int(resources["billing"])/(3600*256)
        if hours<=0:
            raise ValueError("A completed source wave lacks its actual billing denominator")
        r=waves[job]
        fresh=sum(b["fresh_origins"] for b in r)
        cpu=sum(b["fresh_cpu_seconds"] for b in r)
        rates.append(dict(state=state,workers=sum(b["workers"] for b in r),fresh_origins=fresh,
                          failed_origins=sum(b.get("failed_origins",0) for b in r),
                          input_bytes=sum(b["fresh_input_bytes"] for b in r),cpu_seconds=cpu,
                          node_hours=hours,origins_per_node_hour=fresh/hours,cpu_seconds_per_node_hour=cpu/hours))
    return rates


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
    first=report/"v27_production_first_partitions_summary.json"
    base_fit=read(first) if first.is_file() else {}
    rates=sustained_rates(report)
    speed=(sum(r["cpu_seconds"] for r in rates)/sum(r["node_hours"] for r in rates)/3600 if rates else
           base_fit.get("fresh_cpu_seconds",base_fit.get("cpu_seconds",0.))/max(1.,base_fit.get("wall_seconds",0.)))
    estimated=0.
    bytes_out=0.
    unknown=[]
    for kind,g in groups.items():
        g["remaining"]=g["total"]-g["retained"]
        g["remaining_bytes"]=g["bytes"]-g["measured_bytes"]
        if not g["measured_bytes"]:
            unknown.append(kind)
            continue
        if speed<=0:
            continue
        g["projected_remaining_cpuseconds"]=g["remaining_bytes"]*g["cpusec"]/g["measured_bytes"]
        g["projected_remaining_bytes_out"]=g["remaining_bytes"]*g["output_bytes"]/g["measured_bytes"]
        estimated+=g["projected_remaining_cpuseconds"]/speed/3600
        bytes_out+=g["projected_remaining_bytes_out"]
    save_json(report/"v27_production_capacity_summary.json",dict(strata=groups,measured_effective_cpus=speed,
              projected_source_node_hours_at_benchmark_rate=None if unknown or speed<=0 else estimated,
              projected_remaining_source_bytes_at_benchmark_rate=None if unknown or speed<=0 else bytes_out,
              unmeasured_strata=unknown, actual_retained_closure=c["summary"],area_seconds=read(fp)["seconds"] if fp.exists() else None,
              readout_seconds=read(sc)["elapsed_seconds"] if sc.exists() else None,
              area_sha=digest(fp) if fp.exists() else None,science_sha=digest(sc) if sc.exists() else None,
              elapsed_seconds=monotonic()-start,
              sustained_parent_allocations=rates,
              rate_basis="Fresh CPU seconds per billed parent-node hour" if rates else "Cold or recovered retained wave; not a sustained allocation rate",
              scope="Real signed origin throughput, stratified by input volume and prior S82 coverage. "
                    "Source fit is forecast separate from whole-footprint reference, identity closure and final readout. "
                    "Small closure/readout timings include their actual fixed scanning costs; no extrapolated science counts."))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use NERSC Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
