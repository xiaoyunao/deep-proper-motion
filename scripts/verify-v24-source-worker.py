"""Compare cold and preloaded isolated workers on identical completed v2.4 cores."""

import gzip, hashlib, inspect, json, os, subprocess, sys, time
from multiprocessing import get_context
from pathlib import Path
from deep_pm.full_coordinate_batch import isolated_fork_core, single_core
from deep_pm.full_coordinate_sources import reference_context
from deep_pm.io import digest, save_json

w = Path(os.environ["PSCRATCH"]) / "deep-proper-motion/v2.4"
root = w / "joint"
work = (
    w
    / "private-startup-trial"
    / f"{os.environ['SLURM_JOB_ID']}-{os.environ['SLURM_STEP_ID']}"
)
work.mkdir(parents=True, exist_ok=False)
assert os.environ["SLURM_CPUS_PER_TASK"] == "2"


def read(p):
    return json.loads(p.read_text())


def logical_digest(p):
    h = hashlib.sha256()
    with gzip.open(p, "rb") if p.suffix == ".gz" else p.open("rb") as f:
        for block in iter(lambda: f.read(2**20), b""):
            h.update(block)
    return h.hexdigest()


plan = read(root / "registration/private_full_coordinate_plan.json")
admission = root / "admission/v24_reference_admission_summary.json"
assert read(admission)["graph_registration_sha256"] == digest(
    root / "registration/private_full_coordinate_plan.json"
)
pool = []
for start in (8064, 12864, 13056, 13248, 13440, 4032):
    for i in range(start, start + 192):
        e = plan["cores"][i]
        folder = root / "sources" / e["core"]
        p = folder / "v22_source_core_summary.json"
        if not p.is_file() or e.get("predecessor"):
            continue
        mb = (Path(e["source"]) / "detections.csv").stat().st_size / 2**20
        if not 4 <= mb <= 32:
            continue
        if read(folder / "private_dispatch.json")["components"] != [0]:
            continue
        pool.append((mb, i))
pool.sort()
assert len(pool) >= 3
selection = [pool[int((len(pool) - 1) * q)] for q in (0.15, 0.5, 0.85)]
roots = {method: work / method for method in ("cold", "warm")}
for d in roots.values():
    d.mkdir()
    for name in ("registration", "graph", "reference", "admission"):
        (d / name).symlink_to(root / name, target_is_directory=True)
save_json(
    work / "selection.json",
    dict(
        registration=digest(root / "registration/private_full_coordinate_plan.json"),
        admission=digest(admission),
        selected=selection,
        rule="Current completed new inputs, main component, 4-32 MiB; select measured file-size quantiles 15,50,85 percent without reading source or QSO values.",
    ),
)
graph = "component-0000/private_c0_unfiltered.npz"
begin = time.monotonic()
ctx = reference_context(str(roots["warm"] / "reference" / graph))
assert ctx[-1] == read(admission)["graphs"]["0"]
preload = time.monotonic() - begin
rows = []
for n, (mb, i) in enumerate(selection):
    name = plan["cores"][i]["core"]
    prod = root / "sources" / name
    before = digest(prod / "v22_source_core_summary.json")
    actual = read(prod / "v22_source_core_summary.json")
    row = dict(input_mib=mb, science=actual["research_solutions"], timing={})
    for mode in ("cold", "warm") if n % 2 == 0 else ("warm", "cold"):
        trial = roots[mode]
        with (work / (f"{mode}-{i}.log")).open("w") as out:
            begin = time.monotonic()
            if mode == "warm":
                child = get_context("fork").Process(
                    target=isolated_fork_core, args=(str(trial), i, out.fileno())
                )
                child.start()
                child.join(200)
                if child.is_alive():
                    child.terminate()
                    child.join()
                    raise RuntimeError(
                        "Isolated worker exceeded 200s for its small input"
                    )
                rc = child.exitcode
                child.close()
            else:
                rc = subprocess.run(
                    [
                        sys.executable,
                        "-um",
                        "deep_pm.full_coordinate_batch",
                        str(trial),
                        "--single-index",
                        str(i),
                    ],
                    stdout=out,
                    stderr=subprocess.STDOUT,
                    timeout=200,
                ).returncode
            row["timing"][mode] = time.monotonic() - begin
        if rc:
            raise RuntimeError(f"{mode} exited {rc}")
        target = trial / "sources" / name
        proof = read(target / "v22_source_core_summary.json")
        for key in (
            "ticket",
            "by_class",
            "funnel",
            "support",
            "physical_r_control_solutions",
            "r_control_solutions",
            "research_solutions",
        ):
            assert proof[key] == actual[key], key
        assert set(proof["private_output_sha256"]) == set(
            actual["private_output_sha256"]
        )
        for f in proof["private_output_sha256"]:
            assert (
                digest(target / f) == proof["private_output_sha256"][f]
                and digest(prod / f) == actual["private_output_sha256"][f]
            )
            assert logical_digest(target / f) == logical_digest(prod / f), f
    if digest(prod / "v22_source_core_summary.json") != before:
        raise RuntimeError("Original source changed")
    rows.append(row)
    print("verified", n, mb, row["science"], row["timing"], flush=True)
files = [
    "full_coordinate_sources.py",
    "coordinate_metric.py",
    "nsc_science_catalogue.py",
    "pilot_production.py",
    "full_reference_run.py",
    "standard_motion.py",
    "stereographic.py",
    "full_coordinate_batch.py",
]
result = dict(
    all_scientific_outputs_decompressed_byte_identical=True,
    source_cores=len(rows),
    scientific_solutions=sum(x["science"] for x in rows),
    by_size=rows,
    shared_preload_seconds=preload,
    reference_admission_sha256=digest(admission),
    selection_sha256=digest(work / "selection.json"),
    worker_entry_sha256=hashlib.sha256(
        (
            inspect.getsource(single_core) + inspect.getsource(isolated_fork_core)
        ).encode()
    ).hexdigest(),
    scientific_implementation_sha256={
        f: digest(Path(inspect.getfile(single_core)).parent / f) for f in files
    },
    scope="Cold subprocess and fresh fork with read-only reference state preloaded, same actual source cores, legacy controls and all output bytes after decompression. Small single-node timing under concurrent load; independent reference admission required for other graphs.",
)
save_json(work / "verified.json", result)
print("Finished", result["scientific_solutions"], preload, flush=True)
