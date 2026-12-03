"""Stage the named public v2.4 products and verify their hashes after transfer."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from deep_pm.public_summary import check_aggregate


# Names on the right are unique in the multi-version public repository.
SUMMARIES = {
    "catalogue/v22_catalogue_ownership_summary.json": "v24_final_ownership_summary.json",
    "catalogue/v22_catalogue_spatial_support_summary.json": "v24_final_spatial_support_summary.json.gz",
    "ngc/v22_fixed_ngc_bright_dark_summary.json": "v24_final_bright_control_summary.json",
    "assessment/v24_output_area_20_summary.json": "v24_output_area_20_summary.json",
    "assessment/v24_output_area_40_summary.json": "v24_output_area_40_summary.json",
    "assessment/v24_source_support_summary.json": "v24_source_support_summary.json.gz",
    "assessment/qso/v24_spectral_pairing_summary.json": "v24_spectral_pairing_summary.json",
    "assessment/qso/v24_qso_quality_summary.json": "v24_qso_quality_summary.json.gz",
    "assessment/qso/v24_common_qso_population_summary.json": "v24_common_qso_population_summary.json",
    "assessment/s82/v24_stripe82_comparison_summary.json": "v24_stripe82_comparison_summary.json.gz",
    "assessment/s82/v24_stripe82_conditional_summary.json": "v24_stripe82_conditional_summary.json",
    "assessment/s82/v24_stripe82_scan_ablation_summary.json": "v24_stripe82_scan_ablation_summary.json",
    "assessment/s82/v24_stripe82_scan_sensitivity_summary.json": "v24_stripe82_scan_sensitivity_summary.json",
}
FIGURES = ["F1_coverage", "F2_trajectories", "F3_qso_precision", "F4_qso_spatial_quality",
           "F5_stripe82", "F6_time_support"]
MANIFEST = "results/summary/v24_final_public_release_summary.json"
FILES = {key: "results/summary/" + value for key, value in SUMMARIES.items()}
FILES["assessment/v24_science_table.md"] = "reports/v24_science_table.md"
for figure in FIGURES:
    for extension in ("pdf", "png"):
        name = f"{figure}.{extension}"
        FILES[f"assessment/figures/{name}"] = f"figures/v24/{name}"


def sha(value):
    return hashlib.sha256(value).hexdigest()


def public_bytes(source, target, content, closure, pairing):
    if source.endswith((".json", ".md")) and re.search(
            rb"/pscratch/|/global/homes/|/Users/|BEGIN [A-Z ]*PRIVATE KEY", content):
        raise ValueError(f"Private path or material in {source}")
    if source.endswith(".json"):
        report = json.loads(content)
        if "closure_sha256" in report and report["closure_sha256"] != closure:
            raise ValueError(f"Different catalogue in {source}")
        if "pairing_sha256" in report and report["pairing_sha256"] != pairing:
            raise ValueError(f"Different spectral pairs in {source}")
        if source.startswith("assessment/s82/") and report["scope"] != "final-frozen-v24":
            raise ValueError(f"Different HLC catalogue in {source}")
        if source.endswith("v24_stripe82_scan_ablation_summary.json"):
            # This particular published schema calls its scalar sample count 'rows'.
            if type(report["rows"]) is not int or report["rows"] < 0:
                raise ValueError("Invalid HLC ablation sample count")
            report = {k: v for k, v in report.items() if k != "rows"}
        check_aggregate(report)
    elif source.endswith(".pdf") and not (content.startswith(b"%PDF-") and content.rstrip().endswith(b"%%EOF")):
        raise ValueError(f"Incomplete PDF in {source}")
    elif source.endswith(".png") and not (content.startswith(b"\x89PNG\r\n\x1a\n") and content.endswith(b"IEND\xaeB\x60\x82")):
        raise ValueError(f"Incomplete PNG in {source}")
    return gzip.compress(content, compresslevel=6, mtime=0) if target.endswith(".gz") else content


def verify(directory):
    manifest = json.loads((directory / MANIFEST).read_text())
    if set(manifest["files_sha256"]) != set(FILES.values()):
        raise ValueError("Release manifest differs from the public allowlist")
    for relative, checksum in manifest["files_sha256"].items():
        if sha((directory / relative).read_bytes()) != checksum:
            raise ValueError(f"Changed public product {relative}")
    closure = directory / FILES["catalogue/v22_catalogue_ownership_summary.json"]
    if sha(closure.read_bytes()) != manifest["closure_sha256"]:
        raise ValueError("Different catalogue closure")


def prepare(joint, directory):
    closure = sha((joint / "catalogue/v22_catalogue_ownership_summary.json").read_bytes())
    if json.loads((joint / "assessment/figures/private_f2_examples.json").read_text())["closure"] != closure:
        raise ValueError("Trajectories originate in another catalogue")
    if closure not in (joint / "assessment/v24_science_table.md").read_text():
        raise ValueError("Table originates in another catalogue")
    pairing = sha((joint / "assessment/qso/v24_spectral_pairing_summary.json").read_bytes())
    hashes = {}
    directory.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=directory.parent) as temp:
        stage = Path(temp) / "release"
        for source, target in FILES.items():
            content = (joint / source).read_bytes()
            value = public_bytes(source, target, content, closure, pairing)
            path = stage / target
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(value)
            hashes[target] = sha(value)
        manifest = dict(closure_sha256=closure, files_sha256=hashes)
        (stage / MANIFEST).write_text(json.dumps(manifest, indent=2) + "\n")
        verify(stage)
        if directory.exists():
            verify(directory)
            if json.loads((directory / MANIFEST).read_text()) != manifest:
                raise ValueError("Existing release has different products; select a new directory")
        else:
            os.rename(stage, directory)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("prepare")
    p.add_argument("joint", type=Path)
    p.add_argument("directory", type=Path)
    sub.add_parser("files")
    sub.add_parser("verify").add_argument("directory", type=Path)
    a = parser.parse_args()
    if a.command == "prepare":
        prepare(a.joint, a.directory)
    elif a.command == "verify":
        verify(a.directory)
    else:
        print("\n".join([*FILES.values(), MANIFEST]))
