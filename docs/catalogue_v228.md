# v2.28 ｜签发 T 的读取、选源和恢复

**正式自行仍从 v2.27 的 `release.json` 读取。** v2.28 复验同一签发件，只新增筛选、核验和统计。固定 v2.23 身份和检测、v2.12 校准、完整双端 T、W0 点值、repeat 条件误差、静止星系参考网，附加平移恒为 (0, 0)。优先使用 **`ra, dec, E, N`**。误读 `pm_e, pm_n` 会把冻结 J 当成本次 T。

签发入口 SHA256 为 `2ff18ee3bab1cd3da56ba26ff2d546a1869c5ac5bed87e5dc3c867b1ca1ecffa`。读取器以同目录的 `release.sha256` 核对入口，按清单验证分片字节摘要和行数。下面同时核对固定签发值。保持签发文件、成员和原质量位只读。主目录的选择、回退和零点局限参见[科学表](../reports/v228_science_tables.md)与[流程复查](../reports/v228_pipeline_audit.md)。

## 从一个小天区开始

在获准的 NERSC 计算节点、具备 NumPy、pandas 和 PyArrow 的 Python 环境中，从研究分支仓库根目录运行。令 `DPM_ROOT` 指向已有私有项目根目录，`DPM_ARCHIVE` 指向获准持久区内同时含 `v2.27` 和 `recovery-8e67c0a` 的独立目录。两者均用规范绝对路径。示例只打印汇总。逐源输出、身份与查询日志留在私有区。

```sh
umask 077
export PYTHONPATH="$PWD/src:$PWD/scripts/v228"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export ENTRY="${DPM_ROOT:?}/v2.27/release.json"
python -B - <<'PY'
import os
import numpy as np
from deep_pm.catalogue_v227 import Catalogue, group
from v228_catalogue import RELEASE, select, STEPS

cat = Catalogue(os.environ["ENTRY"])
if cat.signature != RELEASE or cat.meta["n"] != 262680024:
    raise ValueError("wrong signed release")
print(cat.meta["n"], len(cat.records))
box = (184.39, 184.59, 4.37, 4.57)
cols = ("ra dec E N r runs nights baseline lever component layer_b layer_c "
        "pointlike sd6 star spec competition reference_used holdout_reference held "
        "pmra_error pmdec_error rho group_warning cov response").split()
a = cat.query(bounds=box, columns=cols)
if a.empty:
    print("empty sky box")
    raise SystemExit
for layer in "ABC":
    print(layer, {k: int(select(a, layer, True, i).sum()) for i, k in enumerate(STEPS)})
dark = a.r.ge(21) & a.r.lt(23)
full = a[dark & select(a, "A", stellar=True, minimum=1)]
print("single", int(full.runs.eq(1).sum()), "multiple", int(full.runs.ge(2).sum()))
stars = a[dark & select(a, "A", stellar=True, minimum=4)]
print("selected", len(stars), "warnings", int(stars.group_warning.sum()))
for component, s in stars.groupby("component"):
    w = np.ones(len(s)) / len(s)
    m = group(s, w, center=(184.49, 4.47))
    print(component, m["n"], m["motion"], m["naive_se"], m["se"])
    faint = s.r.ge(22).to_numpy(dtype=bool)
    if faint.any() and (~faint).any():
        d = group(s, faint/faint.sum() - (~faint)/(~faint).sum(), center=(184.49, 4.47))
        print("faint minus bright", d["motion"], d["se"])
PY
```

这个普通场演示误差传播。不同星等的普通恒星可能有不同运动，差分不能直接解释为零点。若要重现星团成员、消光改正、旁场和权重，使用 [NGC 5466 回查](../scripts/v228/v228_cluster.py)及相应私有成员掩膜。

- 矩形边界按 T 位置过滤，单位度，两个方向均左闭右开。`bounds=(359.97, .03, -1., 1.)` 跨赤经零度。天空占用复核以母表 J 的 `ra_deg, dec_deg` 为主，另报 T 边界变化。归属格、非空格、观测机会面积和有效面积分列。
- 已知私有身份时用 `cat.query(physical_id=ids, columns=cols)`。传入完整小写十六进制身份，索引只筛候选分片，读表器再逐一核实全键。仅按身份未命中返回 `not_processed`。增加层、分片、质量或矩形限制后未命中返回 `outside_selection`，需去掉过滤复查身份。空矩形查询返回空表。任何情况均不会自动填入 J。
- 大区域用 `for a in cat.iter_parts(bounds=box, columns=cols): ...` 逐块汇总，不给 `bounds` 会读全域。仅作计数时去掉 `cov, response`，保留筛选用列。读取器自动附上 `physical_id, status, partition`。不按文件块平均分位数。首次触及每个分片会完整核验摘要，先核算 I/O 代价。

## 同一主表的三层与严格恒星候选

|层|身份范围|签发分母|
|---|---|---:|
|A|已登记且实际扫描的 SDSS × NSC 联合多历元有限解，形态不限，允许未知 r，本次 A 内未知 r 为 0|262,680,024|
|B|A 内旧 `passes == 127`，复现历史推荐层|73,920,227|
|C|B 内观测 21 ≤ r < 23|23,542,832|

三层嵌套。仅单巡天、联合仅双历元或未取得有限解的对象需回查[历史母表](catalogue_v223.md)。`r` 优先 NSC 有效 MAG_AUTO 中位，次选 SDSS r modelMag。保留缺测。光谱 r、项目观测 r 与星团消光改正 r₀ 的范围不能互代。

- `passes` 的 1、2、4、8、16、32、64 分别要求已知 r < 23.5、SDSS 原生类型仅 6、NSC 星性中位 ≥ 0.8、无竞争、未参与训练参考、原时基 ≥ 10 年、J 双轴标准误分别 ≤ 10 mas/yr。最后一位不使用 T 的误差。B 和 C 都可能含光谱对象和回退源。
- [`select(rows, layer, stellar, minimum)`](../scripts/v228/v228_catalogue.py) 返回布尔掩膜。`stellar=True` 要求 `pointlike`、`sd6`、`star ≥ 0.8`，排除 `competition, reference_used, holdout_reference, held` 并显式排除 `spec`。单用旧读取器的 `candidates` 会少做最后一步。严格候选仍有误分类风险，不能从光谱 QSO 留存率推断恒星纯度。
- `step(rows)` 给最高累积级别。0 全保留，1 全部访次有局部支持，2 再要求实际 SDSS 扫描 ≥ 2，3 再要求联合时基 ≥ 10 年，4 再要求 NSC 独立站点夜 ≥ 2，5 再要求 ≥ 5 夜。用 `minimum` 取至少该级的记录。所有级别都不切实测自行或残差。

**普通暗星**可从 A 的观测 21–23 等严格候选、4 级起步，用 5 级检查夜数敏感性，按科学用途另报 B、C 交集和损失。**单早扫**从 1 级另取 `runs == 1`，按时基和站点夜分层。晚端重复只能检验共享早端下的差分，不能独立验证该早扫的误差。**小场绝对运动**先定成员和旁场，再匹配支持、星等、颜色和观测条件。局部参考不足、竞争或高杠杆单列。优先使用同场、同条件的独立外参评估场间系统误差，禁止直接扣除 QSO 的统计残差。

## 字段与误差

|字段|使用口径|
|---|---|
|`ra, dec, E, N`|ICRS，J2015.5。位置以度计。E = μα* 已含 cos δ，N = μδ，单位 mas/yr。与 `pmra, pmdec` 对应。|
|`runs, nights, baseline`|实际 SDSS 物理 run 数、NSC 站点夜数、联合年数。历史 `sdss_runs, nsc_nights, span_years` 仅供对拍。|
|`early, nfit, active_s, active_n`|早期访次、总访次、早晚两端有局部支持的访次。回退数分别是 `early-active_s` 和 `nfit-early-active_n`。|
|`status`|全支持 `processed`，部分回退 `partial`，全部回退 `no_local`。后两种仍有真实地基拟合，回退指局部位置改正缺少支持。|
|`group_warning, lever`|参考自参与、竞争、最大观测组杠杆 > 0.8 或局部回退触发警告。无警告不保证绝对零点准确。|
|`ve, vn, en, rho`|E、N 方差与协方差以 (mas/yr)² 计，相关系数无量纲。读取器提供 `pmra_error, pmdec_error`。|
|`cov, parts, response, photo`|按行恢复为 4×4、5×4×4、48×4、4×2。状态顺序为东位置、东自行、北位置、北自行，位置扰动单位 mas。|

W0 中每轴 50 mas 底噪参与拟合，报告误差已按 repeat 传播。勿另加底噪或重复加公共项。单源自行子阵为 `cov.reshape(4,4)[1::2,1::2]`。同一分量内由 `group` 把状态响应和协方差搬运到同一中心，先并重号权重，在每次同步实现中按有符号权重合成响应，再用 47 作分母估计公共协方差。独立项从每源总阵扣除相应公共阵后按权重平方累加。`naive_se` 忽略源间相关，`se` 含已建模公共项。跨分量须分别算并单独论证跨网相关。未建模场偏、成员污染、内禀运动、外参误差另列。详细字段见 [v2.27 原始字典](catalogue_v227.md)。

## 私有持久副本与隔离复验

`DPM_ARCHIVE/v2.27` 保持同一签发件相对路径，包括入口及摘要、2,266 个正式 Parquet、256 个身份索引桶。恢复包 `recovery-8e67c0a` 另存读码、字典、环境、签名和回执。核对私有交接记录中的清单摘要、属主、访问权限与剩余预算后，直接在持久区查询即可，无需复制到临时区。不要把计划文件当作归档成功的凭证。

```sh
set -eu
umask 077
archive="${DPM_ARCHIVE:?}"
recovery="$archive/recovery-8e67c0a"
(cd "$recovery" && python -IBu tests/runtime.py "$archive")
```

以上命令使用新解释器和归档读取器，检查恢复清单、冻结入口、身份索引与直接读片、四分量、修订与回退、跨零、亮暗组及同步响应。它输出的是验证样例的统计，亮暗差使用冷读测试子集的简单权重。正式 NGC 5466 结论另用完整回查、交集和配平。本次使用原有 Python 3.8 和匹配的 NumPy、Pandas，运行器先验证独立保存的 PyArrow 17.0.0，再从持久区运行原检查。隔离测试需在持久路径执行，不能将原 PScratch 目录填成归档目录。

如需逐件复核全部查询文件，在已计入预算的计算节点另行执行下列命令。它要读完整份约 392 GiB 的数据和索引。只做小范围查询无需重复整表校验。

```sh
python -IBu scripts/v228/v228_archive.py verify "$archive/v2.27" "$recovery/restore/source.json"
```

日常从持久副本选源时先用 `export ENTRY="$archive/v2.27/release.json"` 和 `export PYTHONPATH="$recovery/reader:$recovery/runtime:$PWD/scripts/v228"`，再运行首例的 Python 部分。三种能力分别核验。

1. 签发目录加索引和读码可供查询、条件误差与群体均值计算。
2. 复验科学统计还需对应角色、光谱、外部星表与成员表。公开图源可复现汇总，无法恢复私有身份。
3. 从观测重算还需原始检测、访次、参考网络、同步抽样及历史运行依赖。持久查询包不替代这些资料。目录版本、实际恢复状态、存储与清理核账见[进度](progress_v228.md)和[保全记录](../reports/v228_cleanup.md)。历史生产的 50 小时追加和额外空间不结转。
