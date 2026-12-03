"""Format the final, version-matched Slurm aggregates and settled allocation ledger."""
import argparse
import hashlib
import json
from pathlib import Path
import runpy


def read(path):
    return json.loads(path.read_text())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def render(work):
    root = work / "joint"
    assessment = root / "assessment"
    proof = root / "catalogue/v22_catalogue_ownership_summary.json"
    closure = read(proof)
    version = sha(proof)
    native_path = root / "native-area/v24_native_reference_area_40_summary.json"
    native = read(native_path)
    area = read(assessment / "v24_output_area_40_summary.json")
    support = read(assessment / "v24_source_support_summary.json")
    spectra = read(assessment / "qso/v24_qso_quality_summary.json")
    hlc = read(assessment / "s82/v24_stripe82_comparison_summary.json")
    stellar = read(assessment / "s82/v24_stripe82_conditional_summary.json")
    pairing_path = assessment / "qso/v24_spectral_pairing_summary.json"
    pairing = read(pairing_path)
    if any(s["closure_sha256"] != version for s in (area, support, spectra, hlc, pairing)):
        raise ValueError("Mixed catalogue versions")
    if (area["native_area_sha256"] != sha(native_path)
            or support["reference_admission_sha256"] != native["reference_admission_sha256"]
            or spectra["pairing_sha256"] != sha(pairing_path)
            or hlc["pair_sha256"] != stellar["pair_sha256"]
            or hlc["scope"] != stellar["scope"] or hlc["scope"] != "final-frozen-v24"):
        raise ValueError("Different geometry, reference graph or stellar/spectral pairs")
    n = closure["retained_common_epoch_solutions"]
    rows = support["conditions"]
    if (n != support["catalogue_count"] or n != area["accepted"]
            or n != pairing["catalogue"] or sum(row["n"] for row in rows) != n):
        raise ValueError("Different final object denominators")
    ops = runpy.run_path(str(Path(__file__).with_name("dispatch-v24-intake.py")))
    usage = ops["accounts"](work)
    terminal = {"COMPLETED", "CANCELLED", "FAILED", "TIMEOUT", "OUT_OF_MEMORY",
                "NODE_FAIL", "BOOT_FAIL", "PREEMPTED", "DEADLINE", "REVOKED"}
    if not usage or any(state not in terminal for state, _, _ in usage.values()):
        raise ValueError("Wait for all project allocations to settle before publishing actual cost")
    hours = sum(actual for _, actual, _ in usage.values())
    r = closure["origin_scope_r_controls"]
    single = sum(row["n"] for row in rows if row["single_run"])
    spans = [sum(row["n"] for row in rows if row["year_low"] >= threshold)
             for threshold in (10, 20, 30)]
    if sum(closure["by_class"].values()) != n:
        raise ValueError("Source classes do not close")
    classes = [closure["by_class"].get(label, 0)
               for label in ("r_existing", "extra_r_anchor", "non_r_anchor")]
    table = [
        "# v2.4 全域科研目录总表", "",
        f"最终 J2015.5 归属回执 SHA256 为 `{version}`。面积按 0.025° 原生网格积分。", "",
        "| 范围或产出 | 数值 |", "|---|---:|",
        f"| 实际 SDSS × NSC 几何相交面积 | {sum(area['square_degrees']['geometry'].values()):,.2f} deg² |",
        f"| 同时具备共同参考与时间支持的面积 | {native['reference_and_time_sqdeg']:,.2f} deg² |",
        f"| 有最终源归属且具备参考与时间支持的面积 | {area['productive_supported_area_sqdeg']:,.2f} deg² |",
        f"| SDSS / NSC 归一化检测，含分块缓冲区 | {area['sdss_normalized_with_halo']:,} / {area['nsc_normalized_with_halo']:,} |",
        f"| 全波段 / physical-r 区块内解 | {r['all_band']:,} / {r['physical_r']:,} |",
        f"| 全域归属与冲突检查后的全波段源 | {n:,} |",
        f"| r 已有 / r 锚点新增 / 非 r 锚点 | {classes[0]:,} / {classes[1]:,} / {classes[2]:,} |",
        f"| 联合时基至少 10 / 20 / 30 年的源（累计） | {spans[0]:,} / {spans[1]:,} / {spans[2]:,} |",
        f"| 其中单 / 多 SDSS run | {single:,} / {n-single:,} |",
        f"| 含失败和取消的实际计费，去重分配 {len(usage):,} 个 | {hours:.3f} CPU 节点小时 |", "",
        "### 严格同源光谱 QSO", "",
        "自行单位为 mas/yr。P68 以零自行为基准，尾部为二维自行模超过 20 mas/yr 的比例。", "",
        "| r | 共同 N | 目录 | P68 | 东 / 北零点 | 东 / 北 NMAD | 尾部 k/N |",
        "|---|---:|---|---:|---:|---:|---:|",
    ]
    methods = (("ours", "本目录"), ("xiao", "Xiao 地基"), ("nsc", "NSC DR2"))
    for lo in (21, 22):
        sample = spectra["faint"][str(lo)]["total"]
        for key, label in methods:
            stats = sample.get("catalogues", {}).get(key)
            prefix = f"| {lo}–{lo+1} | {sample['common']:,} | {label} |"
            if stats is None:
                table.append(prefix + " — | — | — | — |")
                continue
            east, north = stats["median"]
            se, sn = stats["nmad"]
            tail = stats["tail_gt20"]
            if tail["n"] != sample["common"]:
                raise ValueError("QSO tail denominator changed")
            table.append(prefix + f" {stats['p68']:.2f} | {east:+.2f} / {north:+.2f} |"
                         f" {se:.2f} / {sn:.2f} | {tail['k']:,}/{tail['n']:,} |")
    table.extend(["", "### 全波段与 physical-r 的相同 QSO", "",
                  "| r | 共同 N | 全波段 P68 | physical-r P68 |",
                  "|---|---:|---:|---:|"])
    for lo in (21, 22):
        pair = spectra["faint"][str(lo)]["physical_r_pair"]
        stats = pair.get("catalogues")
        values = f"{stats['ours']['p68']:.2f} | {stats['r']['p68']:.2f}" if stats else "— | —"
        table.append(f"| {lo}–{lo+1} | {pair['common']:,} | {values} |")
    table.extend(["", "### Stripe 82 恒星的外部一致性", "",
                  "r 取 HLC 光度。列出机会母样本和四路共同恒星数。P68 为相对 HLC 的二维差值，单位为 mas/yr；两侧可共享 SDSS 观测。", "",
                  "| HLC r | 母样本 N | 共同 N | 本目录 ΔP68 | Xiao ΔP68 | NSC ΔP68 |",
                  "|---|---:|---:|---:|---:|---:|"])
    for name, cell in hlc["magnitude"].items():
        if sum(v["common"] for v in stellar["bins"][name]["by_sdss_run"].values()) != cell["common"]:
            raise ValueError("HLC scan subsets do not close")
        stats = cell["delta_to_hlc"]
        values = " | ".join(f"{stats[m]['radial_p68']:.2f}" if cell["common"] >= 20 else "—" for m, _ in methods)
        table.append(f"| {name} | {cell['parent']:,} | {cell['common']:,} | {values} |")
    table.extend(["", "HLC 表保留各档分母；少于 20 个共同恒星的单元仅展示计数。"])
    return "\n".join(table) + "\n"


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    content = render(a.work)
    a.output.parent.mkdir(parents=True, exist_ok=True)
    tmp = a.output.with_suffix(".pending")
    tmp.write_text(content)
    tmp.replace(a.output)
