"""Reclassify signed incremental track members with both surveys' native semantics."""
from collections import Counter
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

from .continuous_reference import verify_directory
from .full_coordinate_sources import component_map, reference_context
from .full_reference_run import local_support
from .io import digest, save_json
from .precision_v03 import calibration_groups
from .selection_semantics import survey_shapes, time_exit
from .stream_json import array_items


def audit(base):
    work=base/"v2.6"
    old=base/"v2.5"
    root=base/"v2.4/joint"
    entries=json.loads((root/"registration/private_full_coordinate_plan.json").read_text())["cores"]
    lookup={e["core"]:e for e in entries}
    mapping,_=component_map(str(root))
    total={}
    for namespace, folder in [("ordinary",old/"private_incremental"),
                              ("stripe82",old/"stripe82-pilot/private_incremental")]:
        outputs=[]
        for proof in sorted(folder.glob("*.json")):
            entry=lookup[proof.stem]
            source=Path(entry["source"])
            parent=json.loads(proof.read_text())
            table=proof.with_suffix(".json.gz")
            if digest(table)!=parent["sha256"] or digest(verify_directory(source,("detections.csv",)))!=entry["source_receipt_sha256"]:
                raise ValueError("Changed frozen members or normalized data")
            cols=["detection_id","survey","morphology","exposure_id","detector_id","ra_deg","dec_deg","observation_time"]
            f=pd.read_csv(source/"detections.csv",usecols=cols,low_memory=False)
            groups=calibration_groups(f)
            comp=mapping.reindex(groups).fillna(-1).to_numpy(int)
            support=np.zeros(len(f),bool)
            for c in set(comp[comp>=0]):
                ix=comp==c
                center,_,names,draws,_=reference_context(str(root/f"reference/component-{c:04d}/private_c0_unfiltered.npz"))
                support[ix],_=local_support(f.ra_deg[ix],f.dec_deg[ix],center,groups[ix],names,draws)
            idx=pd.Index(f.detection_id)
            if not idx.is_unique:
                raise ValueError("Nonunique physical measurement")
            survey,shape,exp,time=f.survey.to_numpy(),f.morphology.to_numpy(),f.exposure_id.to_numpy(),f.observation_time.to_numpy()
            count=Counter()
            labels=[]
            for row in array_items(table):
                ix=idx.get_indexer(row["detection_ids"])
                if min(ix)<0:
                    raise ValueError("Missing saved member")
                ix=ix[support[ix]]
                if len(ix)!=row["astrometric_support"]:
                    raise ValueError("Frozen native support differs")
                native=survey_shapes(survey[ix],shape[ix])
                original=row["status"]
                state=original
                if original=="time_rank":
                    state=time_exit(survey[ix],exp[ix],time[ix],False)
                    if state is None:
                        raise ValueError("Unexplained time_rank")
                count[(state,native["nsc_class_star"]["state"])]+=1
                ns=native["nsc_class_star"]
                labels.append(dict(member=row["candidate_member_sha256"],status=state,
                         nsc_state=ns["state"],unknown_fraction=ns["unknown_fraction"],legacy_median=ns["legacy_median"],
                         valid_median=ns["valid_median"],sdss_types=json.dumps(native["sdss_type_counts"],sort_keys=True),
                         sdss_missing=native["sdss_missing"],sdss_invalid=native["sdss_invalid"]))
            path=work/"selection"/namespace/(proof.stem+".parquet")
            path.parent.mkdir(exist_ok=True,parents=True)
            pd.DataFrame(labels).to_parquet(path,index=False)
            if sum(n for (s,k),n in count.items() if s=="finite_candidate")!=parent["exit_counts"].get("finite_candidate",0):
                raise ValueError("Finite candidate count changed")
            outputs.append(dict(input_sha256=parent["sha256"],labels_sha256=digest(path),
                                counts=[[*k,n] for k,n in sorted(count.items())]))
        if len(outputs)!=8:
            raise ValueError("Missing signed pilot cores")
        totals=Counter()
        for item in outputs:
            totals.update({(s,k):n for s,k,n in item["counts"]})
        total[namespace]=dict(cores=len(outputs),states=[[s,k,n] for (s,k),n in sorted(totals.items())])
        save_json(work/"selection"/namespace/"binding.json",outputs)
    save_json(work/"public/v26_selection_summary.json",dict(samples=total,job=os.environ["SLURM_JOB_ID"],
        semantics="Native-reference-supported members; finite candidates use their saved fitted measurements. Derived metadata only."))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use a Slurm allocation")
    audit(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
