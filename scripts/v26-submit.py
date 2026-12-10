"""Submit budget-bounded v2.6 allocations and reserve certification time."""
import argparse
import os
from pathlib import Path
import runpy

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--after", nargs="+", default=[])
    p.add_argument("--final", action="store_true")
    p.add_argument("--qos", choices=("shared", "regular", "debug"), default="shared")
    p.add_argument("name")
    p.add_argument("cpus", type=int)
    p.add_argument("gib", type=int)
    p.add_argument("minutes", type=int)
    p.add_argument("module")
    p.add_argument("arguments", nargs=argparse.REMAINDER)
    a = p.parse_args()
    if min(a.cpus, a.gib, a.minutes) < 1 or a.cpus > 256:
        p.error("Invalid resource request")
    if a.qos in ("regular", "debug") and a.cpus < 128:
        p.error("Reserve the full CPU node in the billing ledger")
    if a.qos == "debug" and a.minutes > 30:
        p.error("Debug allocations are limited to 30 minutes")
    checkout = Path(__file__).resolve().parent.parent
    work = Path(os.environ["PSCRATCH"]) / "deep-proper-motion/v2.6"
    launcher = [str(checkout / "scripts/v26-worker.sh"), str(checkout), a.module, *a.arguments]
    submit = runpy.run_path(str(checkout / "scripts/v25-submit.py"))["submit"]
    submit(work, a.cpus, a.gib, a.minutes, a.name, launcher, a.final, a.after,
           budget=40., reserve=2., prefix="dpm26", qos=a.qos,
           required_free=(480,180000) if a.module in {"native_prep_v26","identity_buckets_v26","bounded_mother_audit_v26"} else None)
