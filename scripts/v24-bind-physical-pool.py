"""Place a process pool on distinct physical cores inside its granted Slurm step."""
import argparse
from pathlib import Path
import os


def representatives(allowed, topology):
    """Return one allowed hardware thread per socket/core pair, in CPU ID order."""
    chosen = {}
    for cpu in sorted(allowed):
        directory = topology / f"cpu{cpu}" / "topology"
        socket = int((directory / "physical_package_id").read_text())
        core = int((directory / "core_id").read_text())
        chosen.setdefault((socket, core), cpu)
    return sorted(chosen.values())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("offset", type=int)
    parser.add_argument("count", type=int)
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    if not os.environ.get("SLURM_STEP_ID", "").isdigit() or not args.command:
        parser.error("Run inside a Slurm step with a command")
    allowed = os.sched_getaffinity(0)
    cpus = representatives(allowed, Path("/sys/devices/system/cpu"))
    if args.offset < 0 or args.count < 1 or args.offset + args.count > len(cpus):
        parser.error(f"Requested pool exceeds the {len(cpus)} available physical cores")
    selection = set(cpus[args.offset:args.offset + args.count])
    os.sched_setaffinity(0, selection)
    if os.sched_getaffinity(0) != selection:
        raise RuntimeError("The effective CPU mask differs from the requested physical pool")
    print("PHYSICAL_CPU_POOL", len(allowed), len(cpus), args.offset, len(selection), flush=True)
    os.execvp(args.command[0], args.command)


if __name__ == "__main__":
    main()
