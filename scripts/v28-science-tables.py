"""Render the same-master quantitative tables from signed public summaries."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path


def render(folder):
    def load(name):
        return json.loads((folder / name).read_text())

    release = load("v28_release.json")
    data_path = folder / "v28_master_readback.json"
    if sha256(data_path.read_bytes()).hexdigest() != release["science_digests"]["v2.8/adoption/science/readback.json"]:
        raise ValueError("Science tables require the released master readback")
    data = json.loads(data_path.read_text())
    if data.get("all_scientific_rows_identical"):
        anchor = folder / "v27_production_science_complete_summary.json"
        if sha256(anchor.read_bytes()).hexdigest() != data["original_science"]:
            raise ValueError("Prior same-master aggregate has changed")
        data = json.loads(anchor.read_text())

    def axes(values):
        return " / ".join(f"{x:+.2f}" for x in values)

    def interval(measurement):
        low, high = measurement["wilson95"]
        return f"{100*measurement['rate']:.2f}% [{100*low:.2f}, {100*high:.2f}]"

    lines = ["# 采用主表的暗端科学统计", "", "## 严格三目录共同光谱 QSO", "",
             "自行单位均为 mas/yr。两轴按东、北排序。P68 取相对零自行的二维模长第 68 百分位。尾部取模长大于 20 mas/yr 的比例，方括号给出对象计数的 Wilson 95% 区间。共同观测组可能使源间误差相关。", "",
             "| 源级 r | 同源数 | 目录 | 两轴零点 | 两轴 NMAD | 二维 P68 | 尾部 |",
             "|---|---:|---|---:|---:|---:|---:|"]
    for row in data["qso"]["strict_three"]["magnitude"]:
        for label, field in (("主表", "adopted"), ("Xiao2025 地基", "xiao"), ("NSC DR2", "nsc")):
            m = row[field]
            if m["n"] != row["n"]:
                raise ValueError("Inconsistent QSO denominator")
            lines.append(f"| {row['magnitude']} | {m['n']:,} | {label} | {axes(m['median'])} | {axes(m['nmad'])} | {m['radial_p68']:.2f} | {interval(m['tail'])} |")

    lines += ["", "## 相同观测模式的三目录比较", "",
              "每行三套运动使用相同的 QSO。零点和 NMAD 依次为东 / 北分量，单位 mas/yr。", "",
              "| 源级 r | 模式 | 共同数 | 目录 | 两轴零点 | 两轴 NMAD | 二维 P68 | 尾部 |",
              "|---|---|---:|---|---:|---:|---:|---:|"]
    for row in data["qso"]["strata"]:
        sample = row["strict_three"]
        counts = {m["n"] for m in sample.values()}
        if len(counts) != 1:
            raise ValueError("Mode comparison requires the same spectra")
        for label, key in (("主表", "adopted"), ("Xiao2025 地基", "xiao"), ("NSC DR2", "nsc")):
            m = sample[key]
            cell = (f"{axes(m['median'])} | {axes(m['nmad'])} | {m['radial_p68']:.2f} | {interval(m['tail'])}"
                    if "median" in m else "样本不足 | — | — | —")
            lines.append(f"| {row['magnitude']} | {row['mode']} | {m['n']:,} | {label} | {cell} |")

    lines += ["", "## 暗恒星外部位置与自行", "",
              "机会分母来自各自外部目录和已登记的实测覆盖。位置回接要求唯一，位移对照沿用同一选择。自行差为主表减外部目录，保留双方的测量误差。HLC 与 GPS1+ 的星等、深度和足迹各异。", "",
              "| 对照 | 外部星等 | 机会数 | 唯一回接数 | 回接率 | 位移对照 | 两轴偏差 | 两轴 NMAD | 二维 P68 | 超过 20 mas/yr |",
              "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for label, field in (("S82 HLC", "hlc"), ("GPS1+", "gps")):
        for row in data[field]:
            m = row["all_matched"]
            if "median" not in m:
                lines.append(f"| {label} | {row['magnitude']} | {row['opportunities']:,} | {row['recover']['k']:,} | {interval(row['recover'])} | {interval(row['shifted'])} | 样本不足 | — | — | — |")
                continue
            lines.append(f"| {label} | {row['magnitude']} | {row['opportunities']:,} | {row['recover']['k']:,} | {interval(row['recover'])} | {interval(row['shifted'])} | {axes(m['median'])} | {axes(m['nmad'])} | {m['radial_p68']:.2f} | {interval(m['tail'])} |")

    lines += ["", "## 23 至 23.5 等的条件自行方差", "",
              "各列给出源级方差份额的东 / 北边际中位数（%），分别取中位数后各项之和可偏离 100%。公共参考项来自同步参考抽样。真实天区零点的偏差仍须结合独立星系和 QSO 图来判断。", "",
              "| 实际观测模式 | 源数 | SDSS 随机 | NSC 随机 | 位置底噪 | 公共参考 |",
              "|---|---:|---:|---:|---:|---:|"]
    for row in data["variance"]:
        if row["lower_r"] != 23.0:
            continue
        cells = []
        for component in ("sdss", "nsc", "floor", "shared_reference"):
            pair = [row[component + "_" + str(i)] for i in (1, 2)]
            cells.append(" / ".join("缺测" if v is None else f"{100*v:.1f}" for v in pair))
        lines.append(f"| {row['mode']} | {row['n']:,} | " + " | ".join(cells) + " |")
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("repository", type=Path)
    args = parser.parse_args()
    print(render(args.repository / "results/summary"), end="")
