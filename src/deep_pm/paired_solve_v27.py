"""Run both independently signed reference choices using one allocation."""
from concurrent.futures import ProcessPoolExecutor
import os
from pathlib import Path
import sys
from .paired_reference_v27 import run

if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use NERSC Slurm")
    base=Path(os.environ["PSCRATCH"])/"deep-proper-motion"
    with ProcessPoolExecutor(max_workers=3) as pool:
        pending=[pool.submit(run,base,Path(sys.argv[1]),1,v) for v in ["original","quality","strict"]]
        for task in pending:
            task.result()
