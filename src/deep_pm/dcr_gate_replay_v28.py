"""Read frozen native members to account for pre-fit exits without fitting a PM."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from io import BufferedReader
import os
from pathlib import Path

import numpy as np
import pandas as pd

from . import final_dcr_v27 as trial
from .io import digest, read_summary, save_json
from .unified_selection_v27 import photometric_visits, sdss_rows, source_photometry, target_mask
from .unified_trial_v27 import CheckedInput


@lru_cache(maxsize=1)
def registration(base):
    rows = read_summary(base/"v2.4/joint/registration/private_full_coordinate_plan.json")["cores"]
    return {r["core"]: r for r in rows}


def replay(task):
    base, archive, folder, core, parent, graph, seal = task
    entry = registration(base)[core]
    target = folder/"gate-replay"/(core+".json")
    mark = folder/"fits"/(core+".json")
    proof = read_summary(mark)
    binding = [seal,entry["source_receipt_sha256"],digest(mark)]
    if target.exists():
        receipt = read_summary(target)
        if receipt["binding"] != binding:
            raise ValueError("Different gate-replay input")
        return receipt

    records, labels = trial.registered_members(base,core,parent)
    if proof["rows"]:
        path = mark.with_suffix(".parquet")
        if digest(path) != proof["sha256"]:
            raise ValueError("Changed registered robust fits")
        saved = pd.read_parquet(path)
        saved = saved.loc[saved.model.eq("native/DCR")].set_index(["slot","sample"],verify_integrity=True)
    else:
        saved = pd.DataFrame(index=pd.MultiIndex.from_tuples([],names=["slot","sample"]))
    compatible = {slot: row for slot,row in records.items() if row["reference_model_sha256"]==graph}
    wanted = {v for row in compatible.values() for v in row["detection_ids"]}
    gates, bands = Counter(), Counter()
    if wanted:
        src = Path(entry["source"])
        rawmark = src/"run_manifest.json"
        if digest(rawmark) != binding[1]:
            raise ValueError("Acquisition receipt changed")
        sha = {k:v for attempts in read_summary(rawmark)["stages"].values() if attempts[-1]["state"]=="completed"
               for k,v in attempts[-1]["outputs"].items()}["detections.csv"]
        raw = CheckedInput(src/"detections.csv")
        columns = ["detection_id","survey","instrument","band","quality_flags","sigma_east_mas","sigma_north_mas",
                   "observation_time","ra_deg","dec_deg","magnitude","magnitude_error"]
        with BufferedReader(raw,buffer_size=1048576) as stream:
            chunks = [d.loc[d.detection_id.isin(wanted)] for d in pd.read_csv(stream,usecols=columns,chunksize=150000)]
        if raw.hash.hexdigest()!=sha:
            raise ValueError("Native input changed")
        data = pd.concat(chunks,ignore_index=True)
        ids = pd.Index(data.detection_id)
        if not ids.is_unique or len(ids)!=len(wanted):
            raise ValueError("Reference members do not resolve one-to-one")
        sdss = sdss_rows(data.loc[data.survey.eq("SDSS"),"detection_id"],archive)
        policy = target_mask(data,sdss)
        photo = photometric_visits(data,sdss)
        time = data.observation_time.to_numpy()
        kinds = (data.instrument.fillna("unknown").where(data.survey.ne("SDSS"),"APO")+"/"+data.band.fillna("unknown")).to_numpy()
    thresholds = {}
    for label in labels.itertuples():
        k = (label.slot,label.sample)
        external = int(np.floor(label.external_r))
        def step(name):
            gates[(label.sample,external,magnitude,name)] += 1
        magnitude = "unavailable"
        if label.slot not in compatible:
            if k in saved.index:
                raise ValueError("Different reference component produced a fit")
            step("outside_trial_component")
            continue
        if label.slot not in thresholds:
            ind = ids.get_indexer(compatible[label.slot]["detection_ids"])
            valid = ind[policy[ind]]
            phot = source_photometry(photo,ind,valid)
            mag = phot["select_mag"]
            reason = (phot["mag_status"] if mag is None else "outside_source_r" if not 21<=mag<23
                      else "insufficient_time" if len(valid)<2 or np.ptp(time[valid])<=0 else "passed_native_and_rank")
            thresholds[label.slot] = mag,reason,kinds[valid]
        mag,reason,valid_kinds = thresholds[label.slot]
        magnitude = str(int(np.floor(mag))) if mag is not None else "unavailable"
        step("compatible_identity")
        step(reason)
        for kind,n in zip(*np.unique(valid_kinds,return_counts=True)):
            bands[(label.sample,external,magnitude,str(kind),reason)] += int(n)
        if (reason=="passed_native_and_rank") != (k in saved.index):
            raise ValueError("Native selection cannot reproduce signed fit availability")
        if k in saved.index:
            row=saved.loc[k]
            if abs(row.mag-mag)>1.e-8:
                raise ValueError("Source r differs from frozen fit")
            step("paired_fits")
            if row.measured_colors: step("measured_colour_covariance")
            if row.is_joint_multi:
                step("joint_epochs")
                if row.chromatic_visits>0:
                    step("chromatic_visits")
                    if label.sample=="QSO" and trial.test_fold(row.run)==0:
                        step("held_QSO")
    def encode(counter):
        return [list(key)+[int(n)] for key,n in sorted(counter.items())]
    result=dict(binding=binding,gates=encode(gates),admitted_visits=encode(bands),labels=len(labels))
    save_json(target,result)
    return result


def run(base, archive, workers):
    folder=base/"v2.8/dcr-registered"
    (folder/"gate-replay").mkdir(exist_ok=True)
    result=read_summary(folder/"registered_endpoint.json")
    parent=folder/"private_fresh_parent.parquet"
    if digest(parent)!=result["parent_sha"]:
        raise ValueError("DCR parent changed")
    frame=pd.read_parquet(parent)
    graph=read_summary(folder/"reference.json")["result"]["graph"]
    seal=[result["parent_sha"],result["reference_sha"],digest(Path(__file__)),digest(Path(trial.__file__))]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futures=[pool.submit(replay,(base,archive,folder,core,rows,graph,seal)) for core,rows in frame.groupby("core")]
        results=[f.result() for f in futures]
    gates,bands=Counter(),Counter()
    for r in results:
        for out,name in [(gates,"gates"),(bands,"admitted_visits")]:
            out.update({tuple(line[:-1]):line[-1] for line in r[name]})
    if sum(r["labels"] for r in results)!=len(frame) or len(results)!=result["origins"]:
        raise ValueError("Incomplete pre-fit denominator")
    fits=pd.concat([pd.read_parquet(p.with_suffix(".parquet")) for p in sorted((folder/"fits").glob("*.json"))
                    if read_summary(p)["rows"]],ignore_index=True)
    pair=fits.loc[fits.model.eq("native/DCR")].merge(fits.loc[fits.model.eq("native/base")],
            on=["core","slot","sample"],suffixes=("","_0"),validate="one_to_one")
    held=pair.loc[pair["sample"].eq("QSO") & pair.is_joint_multi & pair.chromatic_visits.gt(0) & pair.run.map(trial.test_fold).eq(0)]
    endpoints=[]
    for i,low in enumerate((21,22)):
        group=held.loc[np.floor(held.mag)==low]
        if len(group)!=result["endpoint"]["n"][i]:
            raise ValueError("Different held endpoint")
        endpoints.append(dict(lower_r=low,n=len(group),physical_runs=group.run.nunique(),
                         base=trial.metrics(group[["east_0","north_0"]].to_numpy()),
                         dcr=trial.metrics(group[["east","north"]].to_numpy())))
    save_json(folder/"gate_replay_summary.json",dict(parent=len(frame),origins=len(results),held=endpoints,
        gates=[dict(sample=k[0],external_r=k[1],source_lower_r=k[2],stage=k[3],n=v) for k,v in sorted(gates.items())],
        admitted_visits=[dict(sample=k[0],external_r=k[1],source_lower_r=k[2],instrument_band=k[3],disposition=k[4],n=v)
                         for k,v in sorted(bands.items())],
        endpoint_sha=digest(folder/"registered_endpoint.json"),
        scope="Per-origin receipts on PScratch. Visits counted per labelled source and per sample, after native flags. Component compatibility precedes photometry. Missing source magnitudes have no source-r bin. Measured colour covariance is a support descriptor; frozen eligibility uses the actual chromatic visit count."))


if __name__=="__main__":
    import argparse
    if not os.environ.get("SLURM_JOB_ID"): raise SystemExit("Use NERSC Slurm")
    parser=argparse.ArgumentParser()
    parser.add_argument("archive",type=Path)
    parser.add_argument("--workers",type=int,default=32)
    a=parser.parse_args()
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",a.archive,a.workers)
