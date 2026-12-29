# v2.27　双端 T 分区目录的读取与误差使用

本轮唯一新入口为 `$PSCRATCH/deep-proper-motion/v2.27/release.json`，配套 `release.sha256`。请以入口 scope 和未处理计数为准。全域 A 指全部母表联合有限解，B、C 是其子集。NSC 单独解、SDSS 单独解和无有限解行留在旧母表。查不到某个对象不能直接推断漏检原因。v2.23 正式 J 和 v2.26 历史面板仍单独只读。

## 范围与完整性

- A 继承 v2.23 的 `primary_sample`，限实际联合、多历元且有解的身份。B 在 A 中要求原 `passes=127`，C 在 B 中另要求观测 `21 ≤ r < 23`。缺 r 的 A 行保留，不能补成亮端。J 的原始质量位不因新协方差或新坐标改变。三层人数有包含关系。
- `release.json` 中 `n` 是本入口总行数。每个 `parts` 记录对应一份正式 Parquet，含相对路径、摘要、行数、B/C 数、母表归属格和状态统计。`batches` 记录批收据摘要，`dependency` 和 `parent` 绑定计划及母表分母。以此清单为准，其他临时文件和历史检验面板都不计入区域。
- 归属按 J2015.5 的母表方位固定。格号为 `floor(RA) + 360 floor[60(1 + sin δ)]`，最北行截到 119。RA 取度，正弦用弧度。查询按 T 的实际坐标，因此边缘选区人数可能与归属格计数不同。实际观测机会面积还取决于足迹掩膜，不能按目标所在格的总面积声明完备性。
- [读取器](../src/deep_pm/catalogue_v227.py)打开时核对入口摘要和版本，首次读各片检查 SHA256 与行数，文件标识变化会再次校验。查询期间遇到数据变化、混合运动值或重复身份，应停止使用并复查签发记录。只读已签发结果无需重建参考网。运行代价和恢复次序见[进度及资源账](progress_v227.md)。

## 在新的计算进程中读取

在 NERSC 已分配的计算节点使用项目环境。入口读取只需要发布分片及读取代码。下列完整例子还读取旧签发的恒星外检和星团面板。逐源内容留在计算节点。示例输出为汇总，调用和正式验收相同的 [widegroups_v227.run](../src/deep_pm/widegroups_v227.py)，不写回目录。

```sh
export b="$PSCRATCH/deep-proper-motion"
cd "$b/v2.27/run"
export PYTHONPATH="$PWD/src:$b/v2.26/run/src:$b/v2.25/run/src:$b/v2.24/run/src:$b/v2.23/run/src:$b/v2.4/code:$b/v2.2/runtime:$b/v2.3/release-85e7040/src:$HOME/projects/deep-proper-motion/.runtime"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMBA_CACHE_DIR="$b/v2.27/numba" MPLCONFIGDIR="$b/v2.27/mpl"
"$HOME/.conda/envs/desi_env/bin/python" - <<'PY'
from pathlib import Path
import os
from deep_pm.widegroups_v227 import run
entry = Path(os.environ["b"]) / "v2.27/release.json"
record = run(entry)
print(record["release"])
p = record["production"]
# 1. 普通场内 21–23 等恒星候选，按 T 位置核对矩形
print(p["sky_box"], p["ordinary"]["mean"]["motion"], p["ordinary"]["mean"]["se"])
# 2. 首区 58 归属格同一候选口径，实际单扫、多扫
print(p["candidates"], p["single"], p["multiple"])
# 3. 跨片的同网条件误差
for label in ("mean", "contrast"):
    q = p["cross"][label]
    print(label, q["n"], q["weight"], q["motion"], q["naive_se"], q["se"])
# 4. NGC 5466 固定历史面板，三行依次为亮、暗、暗减亮
c = record["history"]["cluster"]
print(c["on"], c["side_counts"])
for label in ("matched1", "background1", "side"):
    print(label, c[label]["motion"], c[label]["se"])
PY
```

1. 普通场、单双扫及跨片示例限冻结首区 58 个归属格、7 片、1,033,384 行。普通区使用主参考分量中候选数最多的来源，取候选天球方向的矢量平均中心。`sky_box` 的 RA、Dec 半宽各 0.1°。`ordinary` 独立取离中心最近的两个星等档各至多 24 人，均值计算的成员与矩形计数可以不同。
2. `candidates(a)` 要求 sd6、star ≥ 0.8、点源分支，并排除竞争、训练参考、held 及留出参考。上述示例另排除 `spec`、限定观测星等并检查测量状态。候选样本未施加自行大小限制，也不保证个体恒星身份。单扫与多扫指实际 SDSS run 数。
3. 跨片示例取主分量中最大分区与其余分区最近的一对候选的球面中点，按上述两档邻近选取，并保证边界两侧都有样本。输出半径、分区数和两档人数保存在 `cross`。差分与均值分别归一。普通恒星可能有真实运动，不能按均值偏离零评价绝对精度。
4. NGC 5466 使用 v2.23 固定 CMD、消光改正、目标环与旁场掩膜及 v2.26 地基结果。`matched1` 为目标环八层空间配平，`background1` 为带面积比负权的旁场扣除，`side` 只看旁场。按历史东、北分量原定义计算。此项是历史回放，不增加生产面积。

## 按区域、质量或身份选源

保持上述环境。保留前例从导入 Path 至设置 entry 的语句，后续可改用下例。正式表只按清单读取，跨赤经零度也支持。对于一个空坐标范围，`query` 返回空表。对指定身份，未命中时无过滤返回 `not_processed`，若限制了层、范围、质量或分片则返回 `outside_selection`。两者都不填 J 的自行。查看母表原因须回查 [v2.23](catalogue_v223.md)。

```python
from deep_pm.catalogue_v227 import Catalogue, candidates, group
import numpy as np
cat = Catalogue(entry)
print(cat.meta["scope"], cat.meta["n"], len(cat.records))
def good(a):
    return (candidates(a) & a.spec.eq(False) & a.r.ge(21) & a.r.lt(23)
            & a.status.eq("processed") & a.lever.le(.8))
cols = "ra dec r runs E N pmra_error pmdec_error component cov response".split()
for block in cat.iter_parts(layer="A", quality=good, columns=cols):
    print(len(block), int(block.runs.eq(1).sum()))
    break
wrap = cat.query(bounds=(355., 5., -90., 90.), layer="C", columns=["ra","dec"])
print(len(wrap))
```

`bounds=(RA起, RA止, Dec起, Dec止)`，各轴左闭右开，起始 RA 大于终止 RA 时跨零。大区域优先用 `iter_parts`，避免把所有响应装入内存。`quality` 接受对当前 DataFrame 逐行返回布尔值的函数。只给 `columns` 时读表器会自动加上 `physical_id, status, partition`。对已确认的私有身份列表 `ids`，用 `cat.query(physical_id=ids)`，不指定列时含完整误差与响应。不要据未知身份推断无自行。单独按分区限制可用 `partitions=[...]`。

## 字段及单位

| 列 | 含义 |
|---|---|
| physical_id、key_id、origin、partition、component | 冻结物理身份、签发键、输入来源、当前文件分区、物理参考网分量。负键是已采纳修订。共用文件分区不代表共用参考分量。 |
| member_sha、nfit、edge | 实际拟合成员原序检测键以换行连接后的 SHA256、总测量数、原归属与来源不同标记。不可直接与排序后计算的其他版本指纹比较。 |
| ra_deg、dec_deg、pm_e、pm_n、owner_cell | 冻结母表 J 坐标、自行及归属，供追溯。 |
| ra、dec、E、N、pmra、pmdec、actual_cell | T 的 ICRS 坐标（度），东向 μα* 和北向 μδ（mas/yr）。两套地基自行列逐值相同。东向已含 cos δ。实际位置所在格由 T 坐标计算。 |
| epoch、weight_version、error_version、zero_applied | 读表时给出的 J2015.5、W0、repeat 和 False。星系参考系，附加量为零。 |
| r、obs_gi、cam、bands、sd6、star、pointlike | 观测 r、g−i、母表仪器和波段集合、SDSS 类型仅为 6、NSC CLASS_STAR 中位数、点源天测分支。缺色保留缺值，原测量分支不变。 |
| spec、historical_role、reference_used、holdout_reference、held、competition | 原光谱标签与历史角色、参与参考、留出参考、原留出、关联竞争。标签缺席不构成外检独立性证明。自参与参考者的误差以既有校准为条件。 |
| early、nfit−early、runs、nights、baseline | 实际早期和晚期测量数、独立 SDSS 扫描和 NSC 站点夜数、联合时基（年）。晚期数是计算量。run 为母表首个扫描标签，sdss_runs、nsc_nights、span_years 为母表统计。 |
| active_s、active_n、status | 分别有局部支持的早期与晚期访次。回退次数为 early−active_s 和 nfit−early−active_n。全部支持为 processed，部分回退为 partial，全部回退为 no_local。后两者保留地基拟合值。 |
| lever、neff、dom、minweight、chi2 | 实际自行影响算子按扫描或观测夜汇总后的最大份额、有效组数、最大份额组、最低稳健权及拟合诊断。 |
| largest、mean_shift | 访次中最大局部参考权重指标及平均位置改正模（mas）。 |
| passes、high_quality、layer_b、layer_c | 旧七项质量位及旧推荐标记，B、C 成员。权 64 仍用 J 的双轴误差 ≤10 mas/yr；不能解释为 T 的新误差筛选。 |
| error_available、group_warning | 有可用条件误差；若参考自参与、竞争、最大杠杆 >0.8 或有局部回退则产生群体警告。无警告也不代表绝对零点通过。 |
| ve、vn、en、rho、pmra_error、pmdec_error | 东、北自行方差、两轴协方差（均为 (mas/yr)²）、无量纲相关系数，以及读表时计算的两轴标准误（mas/yr）。 |
| cov、parts、response、photo | 总协方差、五项分量、同步公共响应、共享测光响应。下述形状均按行优先恢复。 |

## 从单源传播到场均值

`cov.reshape(4,4)` 对应 (东位置, 东自行, 北位置, 北自行)，位置扰动用 mas。自行子阵取行列 1、3（从零计）。`parts.reshape(5,4,4)` 的五项依次为早端原生、晚端原生、底噪、同步参考与系数、测光。W0 以原生误差和每轴 50 mas 底噪拟合，repeat 用实际终权和影响矩阵传播报告方差。不能再加 50 mas，也不能将 W0 全轨误差与 repeat 相加。外参误差、未知星团内禀运动及未建模系统误差均不含在内。

`response.reshape(48,4)` 是同序、带符号公共状态响应（float32）。`photo.reshape(4,2)` 是同一源跨测量共享的颜色和星等响应，已经进入该源测光项。对同一参考分量，`group` 将响应搬到给定中心，按源居中，取 47 作样本协方差分母。先从总阵扣去各自的公共阵，再将剩余项按权重平方和合成；对每个同步实现先按有符号权重求和，再计算公共阵。两者相加得到 `full`，对角开根号为 `se`，忽略源间相关时为 `naive_se`。同一身份的重复视图先合并权重，内容冲突会报错。拒绝将不同参考分量的同号抽样直接相加。

下例的 `a` 为同一分量、邻近天区内的两档成员表，需含 `physical_id, ra, dec, r, component, E, N, cov, response`。选定实际中心 `(ra0,dec0)` 后按最短大圆平行搬运。权重由调用者归一，不应将角距很大的群体视为一个运动场。

```python
assert a.component.nunique() == 1 and a.physical_id.is_unique
bright = (a.r.ge(21) & a.r.lt(22)).to_numpy()
faint = (a.r.ge(22) & a.r.lt(23)).to_numpy()
assert bright.any() and faint.any()
mean = group(a, np.ones(len(a))/len(a), (ra0,dec0))
delta = group(a, faint/faint.sum() - bright/bright.sum(), (ra0,dec0))
print(mean["motion"], mean["naive_se"], mean["se"])
print(delta["motion"], delta["se"])
```

误差解释须结合[科学验收](../reports/experiment_A_v2.27_catalogue_production.md)。相邻源的零点或测量误差可以相关。同场差分宜配平颜色、亮度和观测条件。绝对群体均值仍需同等亮度和采样下的独立局部外参。不能把真实恒星的大自行直接当作错配剔除。

### 全域查询索引

`lookup.sky` 给每个分片实际 T 位置占用的格，筛候选片时保留纬度边界余量，最终仍查 T 的双精度坐标。按身份查时，`lookup.physical` 用前 8 位二进制选桶。每条小端 uint64 的高 48 位是成员哈希前缀，低 16 位给出分片在 `lookup.order` 中的序号。任何前缀碰撞完整保留所有候选片，实际按完整身份比对。身份索引与正式分片均按入口摘要核验。索引只加速查找，不能替代正式分片。运行四个示例时只查冻结区域。若需全 A 恒星候选分布，请按上面的迭代器逐块汇总，不把多亿行一次载入内存。

### 夜数与早期发布统计

`runs` 与 `sdss_runs` 全表一致。统计晚端请用 `nights`。对 159,482 个与 `nsc_nights` 不同的身份，旧仪器名缺失或不能映射时旧汇总不计该访次的站点夜。保留原值可重现全部差异。使用曝光标识里的 c4d、k4m、ksb 恢复站点，采用 TT 转 UTC 后的观测时刻按站点当地正午切分，逐条匹配已签发的站点夜。详见[只读复核](../results/summary/v227_nights.json)。这一步没有增加新曝光，也不改变原筛选位。
