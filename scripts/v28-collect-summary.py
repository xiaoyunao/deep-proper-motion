"""Copy the explicit public release summaries and scientific figures from NERSC."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory


def collect(repo,host,scratch):
    if not re.fullmatch(r"[a-zA-Z0-9_.@-]+",host) or not re.fullmatch(r"/[a-zA-Z0-9_./-]+",scratch) or ".." in Path(scratch).parts:
        raise ValueError("Use an explicit host and a clean absolute project directory")
    outputs={
        "dcr-registered/gate_replay_summary.json":"results/summary/v28_dcr_native_gates.json",
        "adoption/release.json":"results/summary/v28_release.json",
        "adoption/assessment.json":"results/summary/v28_motion_acceptance.json",
        "adoption/science/readback.json":"results/summary/v28_master_readback.json",
        "adoption/science/held_motion.json":"results/summary/v28_held_motion.json",
        "adoption/science/archive_and_seasons.json":"results/summary/v28_archive_and_seasons.json",
        "adoption/science/faint_motion.json":"results/summary/v28_faint_motion.json",
        "adoption/science/stationary_motion.json":"results/summary/v28_stationary_motion.json",
        "adoption/science/control_rates.json":"results/summary/v28_motion_control_rates.json",
        "motion-evidence/refit_recovery.json":"results/summary/v28_refit_recovery.json",
        "motion-evidence/evidence_summary.json":"results/summary/v28_motion_search.json",
        "gaia-opportunity/summary.json":"results/summary/v28_gaia_opportunity.json",
        "residuals/redshift_transfer.json":"results/summary/v28_redshift_transfer.json",
        "residuals/qso_galaxy_transfer.json":"results/summary/v28_qso_galaxy_transfer.json",
        "adoption/science/ground_motion_trajectories.png":"figures/v28_production/ground_motion_trajectories.png",
        "adoption/science/ground_motion_trajectories.pdf":"figures/v28_production/ground_motion_trajectories.pdf",
    }
    with TemporaryDirectory() as temp:
        stage=Path(temp)
        with TemporaryDirectory() as control:
            # One authenticated connection for the entire allowlist.
            opts=["-o","BatchMode=yes","-o","ControlMaster=auto","-o","ControlPersist=20",
                  "-o","ControlPath="+str(Path(control)/"ssh")]
            try:
                for source,dest in outputs.items():
                    local=stage/Path(dest).name
                    subprocess.run(["scp","-q",*opts,host+":"+scratch+"/v2.8/"+source,str(local)],check=True)
            finally:
                subprocess.run(["ssh",*opts,"-O","exit",host],capture_output=True)
        result=json.loads((stage/"v28_release.json").read_text())
        if result["version"]!="v2.8" or not result["master_rows"]:
            raise ValueError("A signed release is required")
        h=lambda p:sha256(p.read_bytes()).hexdigest()
        digests=result["science_digests"]
        for remote,dest in outputs.items():
            local=stage/Path(dest).name
            key="v2.8/"+remote
            if key in digests and h(local)!=digests[key]:
                raise ValueError("Changed release readback: "+remote)
            if local.suffix==".json":
                json.loads(local.read_text())
        readback_sha=h(stage/"v28_master_readback.json")
        for name in ("v28_stationary_motion.json","v28_faint_motion.json"):
            if json.loads((stage/name).read_text())["readback"]!=readback_sha:
                raise ValueError("External controls differ from the adopted scientific readback: "+name)
        readback=json.loads((stage/"v28_master_readback.json").read_text())
        if json.loads((stage/"v28_motion_control_rates.json").read_text())["staged"]!=readback["staged"]:
            raise ValueError("Motion controls differ from the accepted membership")
        gates=json.loads((stage/"v28_dcr_native_gates.json").read_text())
        if gates["endpoint_sha"]!=digests["v2.8/dcr-registered/registered_endpoint.json"]:
            raise ValueError("DCR denominator and signed decision differ")
        examples=json.loads((stage/"v28_archive_and_seasons.json").read_text())
        for name,expected in examples["figures"].items():
            if Path(name).name!=name or h(stage/name)!=expected:
                raise ValueError("Trajectory figure changed")
        import shutil
        for dest in outputs.values():
            target=repo/dest
            target.parent.mkdir(exist_ok=True,parents=True)
            shutil.copyfile(stage/target.name,target)
    print("Verified",len(outputs),"public products")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("repo",type=Path)
    p.add_argument("host")
    p.add_argument("scratch",help="Absolute private project directory, supplied at runtime")
    a=p.parse_args()
    collect(a.repo,a.host,a.scratch)
