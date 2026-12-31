# v2.28 科学复验与中断恢复

本轮核对同一签发件。生产锚为研究分支 `experiment-a-v2.7-unified-main` 上的 `8e67c0a38c54f3f1cf2de026bb2ad79e05830727`。v2.23 决定身份和成员，v2.12 决定校准，完整双端 T、W0 点值和 repeat 条件协方差保持冻结。参考系由星系定义，附加平移为零。**不得重投已签产品、重跑全域拟合或按本次评价改零点和成员。** 对已完成任务优先查验回执。本文的参数用于识别原步骤，以及仅在授权、缺件和资源均核实后补齐独立步骤。没有新的资源授权。

|需求|入口|需要的资料|
|---|---|---|
|按天区或身份读表、筛选、群体误差|[目录手册](catalogue_v228.md)|签发包与原读取器|
|只重画图表|本文末节|同一交付提交中的公开汇总、画图脚本与基线图源|
|复核统计和身份|下列 P1、P2|另需获准的真实成员、历史角色、外部星表和私有缓存|
|复查位置与误差传播|限量 `v228_replay.py`|另需原观测、网络和同步扰动。查询副本无法替代这些输入|

本次任务书、目标原件与摘要见[进度清单](progress_v228.md)。步骤状态、终账和清理依据见[保全记录](../reports/v228_cleanup.md)。结果与采用范围见[科学表](../reports/v228_science_tables.md)和[流程复查](../reports/v228_pipeline_audit.md)。复读历史检验集属于重放，不能作第二份新盲测。

## 1. 版本、输入和运行隔离

公开脚本统一位于 [scripts/v228](../scripts/v228)。私有运行快照中脚本直接位于 `$k`。公开副本中的路径别名需映射回经批准的私有输入，原执行文件以各分配的 `.source`、独立步骤 `.step` 和私有交接记录为准。不要用后来修改或脱敏后的文件覆盖旧快照，也不要把公开源文件的哈希当作当时的执行哈希。

私有计算限获准的 NERSC CPU 计算节点。先核实各路径的规范绝对路径、属主和访问控制。`DPM_ROOT` 为既有项目根，`DPM_ARCHIVE` 为另一个私有持久区根，`DPM_RUNTIME` 为历史 Python 依赖目录。`DPM_ACCOUNT` 为批准使用的 CPU 账户，`XIAO` 指向保留原行序的 Xiao2025 V3 FITS，`DR16Q` 指向原 DR16Q v4 FITS。公开脚本另读 `DPM_QUOTA_PROJECT`（获批配额组）与 `DPM_ENV_BIN`（计算环境 bin）。`DPM_ARCHIVE` 应为个人获批持久区下的 deep-proper-motion 目录。`sources.json` 分列运行代码与去路径副本的哈希。原封装可能按固定相对布局寻找这些文件，必须先核对实际解析结果和摘要。不要把账户、逐行数据、回执或日志写入公开树。

```sh
set -eu
umask 077
export b="$DPM_ROOT" v="$DPM_ROOT/v2.28" k="$DPM_ROOT/v2.28/run"
test "$(realpath "$DPM_ROOT")" = "$(realpath "$PSCRATCH/deep-proper-motion")"
test "$(realpath "$DPM_RUNTIME")" = "$(realpath "$HOME/projects/deep-proper-motion/.runtime")"
test "$(realpath "$XIAO")" = "$(realpath "$PSCRATCH/proper_motion/desipm.fits")"
test -f "${DR16Q:?}" && test -d "${DPM_ARCHIVE:?}" && test -d "${DPM_ENV_BIN:?}"
: "${DPM_QUOTA_PROJECT:?}" "${DPM_ACCOUNT:?}"
export XIAO DR16Q DPM_ARCHIVE DPM_ENV_BIN DPM_QUOTA_PROJECT DPM_ACCOUNT
entry="$b/v2.27/release.json"
q="$b/v2.23/private_quality_frozen.parquet"
recovery="$DPM_ARCHIVE/recovery-8e67c0a"
cd "$k"
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONPATH="$b/v2.27/run/src:$b/v2.26/run/src:$b/v2.25/run/src:$b/v2.24/run/src:$b/v2.23/run/src:$b/v2.4/code:$b/v2.2/runtime:$b/v2.3/release-85e7040/src:$DPM_RUNTIME"
(cd kit && sha256sum -c SHA256SUMS)
sha256sum -c pins
```

这些核对仅限原私有环境的计算回放。独立读表不依赖上述工作盘。历史 worker 和 aux 会重设 PYTHONPATH，原始配对读码按工作盘相对层级定位 V3。

使用与 `$recovery/manifest.json` 的 `env.python`、`env.packages`、`env.modules` 一致的 CPython、包版本和导入摘要。核对 NumPy、pandas、SciPy、PyArrow（含 Zstandard）、DuckDB、Astropy、healpy，图件另需 Matplotlib、相同字体与后端。运行 `python -Bu`，关闭优化，必须启用断言。隔离恢复才使用 `-I`。重点检查实际导入的 `catalogue_v226`、`catalogue_v227` 和 `lookup_v227`。前者来自历史运行树，不能仅按同名文件推断。缓存、临时文件和图形配置均指向本次私有工作区。

`pins` 相对 `$k` 寻址。下表以 `$b` 为基准，任一不一致先核对挂载与版本。禁止改摘要适配当前文件。

|冻结输入|SHA256|
|---|---|
|`v2.27/release.json`|`2ff18ee3bab1cd3da56ba26ff2d546a1869c5ac5bed87e5dc3c867b1ca1ecffa`|
|`v2.26/solution.json`|`cca228c0408d53e097485d593c2ee6d818885c34006c223dc2dd29083f0a0c24`|
|`v2.23/release.json`|`fdb7c28ddf349289f12520011c61a8a4456e4ee272a9f53412003f357d3e278b`|
|`v2.12/release.json`|`83bcffaa47fc3a3d709cdef079d667d6f3b52e6932fe8413bec2f8b23810758b`|
|`v2.23/private_quality_frozen.parquet`|`7f3e6be6c2b11354a42e03eb7a995ffd1f09764e28c8238a3d50341d239f244f`|
|`v2.9/adopted/v2.8/adoption/science/private_spectra.parquet`|`a0826c710787ba08618eb81b79b213f38d52d5e6e8c6147284aef6c0de9df41f`|

## 2. 调度、预算与恢复界线

1. 先查实时 CPU 和 GPU 个人及项目余额、有效期、在途最坏承诺、24 小时结算滞后、队列政策和两端配额。合并 `v2.27/ledger.json` 与交接后 `sacct -X` 父单。`v228_submit.py status` 仅在无活动父单时于私有运行区核账，会写私有流水并可能收紧上限。`journal.lock` 串行保护至父单结束，运行中查调度器及现有日志即可。
2. 本轮普通账起点 3.0222395833，保留 2.00。开账未归属的 515 节点秒只扣一次。计费节点小时上限取 0.879184、1.20、安全余额的 10%、普通余减保留与其他新增开销、此前更紧上限之最小非负值。先导合计不超过 0.03 和上限 10% 二者低者。至少保留 15% 独立复验。GPU 为零。条件账封存，生产追加不结转。
3. `v228_submit.py PHASE MINUTES PHYSICAL_CORES HIGH_GiB HIGH_ITEMS` 是调度接口，后两项为新增峰值。限 CPU `shared_interactive`，1–60 分钟，1–64 物理核，单节点。提交预留 `cores × (60 × minutes + 20) / 460800`，结算用父单 `billing × elapsed_seconds × QOS_factor / 921600`，失败和重试均计，内层步骤不重复计。每次先核实实际单位。PScratch 增量 ≤50 GiB 和 5,000 项，留 ≥500 GiB 和 20 万项。Mac 增量 ≤1 GiB，留 ≥5 GiB。持久区另计。
4. `v228_worker.sh PHASE CORES MINUTES` 写 `jobs`、源码摘要、日志、空间记录，每 15 秒检查项目增量，到防护阈值即中断。`v228_steps.sh PHASE` 按 `pilot* → protect* → census* → pairs*` 分派。`v228_aux.sh NEW_LABEL SCRIPT ARGS...` 仅用已分配的空闲核，记录脚本摘要及独立输出。`v228_share.sh` 和 `v228_inside.sh` 是历史并发步骤，前者仅在同一保全父单确认私有副本已逐件验证后才允许共享，禁止把它们作为通用重启入口。
5. 恢复先对照 `intent-*`、`jobs`、`bills.jsonl`、`private_audit.jsonl`、父单终态、各子步骤日志和数据摘要。父单失败时保留已通过的子步骤，退出码为零仍需读回。文件存在或非空只表示可能已写，不能代替完整性检查。发现半写、缺失摘要、输入漂移或尚在运行即隔离受影响步骤。不得移除意向记录、覆盖旧输出或直接重发同名阶段。只对确认缺失且获准的步骤用新标签和独立目的地恢复，核实依赖后再继续下游。

## 3. P0 保全与冷启动

- 首次先导读原件和 `pins`。`v228_probe.py` 无参数，只探查私有输入结构。`v228_archive.py self-test` 检验归档边界。`v228_catalogue.py`、原件 `kit/v228_pairs.py`、`v228_cluster.py` 分别传 `--self-test`。实际采用的顶层 `v228_pairs.py` 以及 `v228_stars.py`、`v228_north.py` 也要各自自检。原件的先导不替代实际统计程序的测试。
- `v228_archive.py plan "$b/v2.27"` 的标准输出是私有 `source.json`。`paths "$v/source.json"` 输出 NUL 分隔的 `files.nul`。默认按签发摘要登记，`--hash-source` 会另读整份数据。`v228_protect.py pilot` 测少量文件。`v228_catalogue.py --entry "$entry" --out "$v/$phase" --pilot 3 --workers 2 --raster` 后接 `kit/v228_pairs.py --qso-dir "$v/$phase" --quality "$q" --pilot --draws 0 --out "$v/${phase}_pairs.json"`，只检验格式和成本。`phase` 必须指向未用的私有先导标签。先导产物不拼入正式统计。
- `v228_protect.py protect` 对照两个入口文件、2,266 个分片及 256 个索引桶。匹配相对路径、大小、SHA256、文件身份和前后状态，查验副本不与原件共享同一 inode。核对完整 `protect*.copy` 后，`v228_bundle.py` 保全读取器、原件、运行环境及回执，登记 `bundle.json`。已签副本直接复读。`v228_inventory.py` 和 `v228_volumes.py remote "$v/disk"` 只作私有盘点，本地盘点对应 `v228_volumes.py mac "$MAC_INVENTORY" "$MAC_PROJECT"`。将两次签过的私有回执与盘点保留在隔离目录，可用 `v228_storage_summary.py "$AUDIT_ROOT"` 复核盘点表。科学恢复不依赖清理。
- 在原保全父单中独立运行 `v228_cluster.py --entry "$entry" --out "$v/ngc5466_direct.json" --private "$v/ngc5466_delta.parquet"`，按旧 NGC 5466 身份直接查 T，保留未命中。`--table` 只查冻结定义。复核原角色和成员摘要后，再与群体计算比较。
- 恢复测试还依赖下一节的 `census/private_cold.json`。初次由 `v228_restore.py` 对照源与副本的逐项回执，放置私有见证和测试读取器。`pairs*` 是历史流程，勿直接重发。原 `v228_cold.sh` 在独立解释器发现环境缺少 PyArrow。补用 `v228_stage_runtime.py` 将实际 PyArrow 17.0.0及其授权文件逐件校验后独立保存，启动 `v228_runtime.py`，读回 `cold.json`。已有归档复验直接执行 `(cd "$recovery" && python -IBu tests/runtime.py "$DPM_ARCHIVE")`，不再复制。逐字节复核用 `v228_archive.py verify "$DPM_ARCHIVE/v2.27" "$recovery/restore/source.json"`，须另计整份 I/O。测试样例不能证明所有原始观测均可重建。

## 4. P1 全域流读与限量重放

|步骤及参数|依赖与验收|
|---|---|
|`v228_attach.py trial --pilot 3 --workers 2`|独立验证带附加标签的读取，不作完整分母。|
|`v228_attach.py census --workers 14`|内部仅一次调用签发读取器，每批 131,072 行，启用栅格。核对 `checks.json` 的整表模式、计数、校验与各产物摘要，另验 `private_cold.json`、`private_hpm.parquet`、`reverse.json` 与反查私表。禁止另起 `v228_catalogue.py` 全表扫描。|
|`v228_area.py --census "$v/census" --out "$v/area"`|读栅格摘要和参考、时基机会掩膜，用 0.05° 球面网格积分。主纬度取 J，按绝对银纬 30° 分界，T 查边界。区分有源、机会和有效面积。|
|`test_census228.py --census "$v/census" --area "$v/area"`|独立复算分母、层级和面积。无参数测试只覆盖模拟数据。|
|`v228_replay.py --out "$v/replay2" --workers 4 --raw`|仅限预选来源块和固定身份。回到 v2.27 运行环境核对输入、网络、双端改正、误差与少量原始观测。检查 `replay.json` 的 `status` 及分项，失败也会写此文件。|

`v228_reverse.py` 在流读时对原光谱母集反查，J2015.5 最近距 ≤0.5″、次近距差 >0.3″及一对一限制。未带标签的几何近邻只作机会审计。`v228_motion.py` 无参数，依赖同一流读的高自行关联及既有外部母集。关联来源、实测速度和可验证分母分别报告。完整性不由仅已命中的比例推断。

三层和严格恒星定义用[筛选说明](catalogue_v228.md)。顺序累加参考全支持、实际多扫描、时基至少 10 年及 NSC 至少 2、5 个站点夜。J 的 `pm_e,pm_n` 与 T 的 `E,N` 必须逐身份对齐，单位 mas/yr。早端单扫子样本没有独立早扫分半，沿用原重复测量的适用条件。

## 5. P2 同源比较和独立读回

以下是**原接口**。私有目录按同一相对结构准备，先查已有产物及其来源。初次步骤间有依赖，不能把表中全部命令当作一次无条件重投。

|输入与阶段|脚本及参数|
|---|---|
|Xiao 原表与光谱|`v228_batch.py V3` 调 `v228_raw.py scan`，保存 `v3-audit.json` 和两份私有配对。`v228_checkinputs.py` 独立抽读原 FITS，验证坐标角距、历元、地基标签、自行和误差及 `raw_identity.json`。|
|QSO 主统计|`v228_pairs.py --qso-dir "$v/census" --quality "$q" --out "$v/paired_main.json" --draws 2000 --seed 228 --workers 4`。使用正式入口与冻结质量表，不传先导或优先子集选项。|
|第二进程|`test_v228_pairs.py --audit --qso-dir "$v/census" --quality "$q" --pairs "$v/paired_main.json" --root "$b" --out "$v/paired_audit.json" --area "$v/area" --workers 4`。核对输入摘要、成员交集、分层、点值和配对区间。|
|并行旁证|`v228_batch.py check` 依次调用 `v228_raw.py score`、`v228_motion.py`、`v228_north.py --root "$b" --qso-dir "$v/census" --dr16q "$DR16Q" --workers 4 --out "$v/north.json"`。先具备 V3 与 census。`check` 不替代主配对核验。|
|恒星与星团|`v228_stars.py --entry "$entry" --xiao "$XIAO" --out "$v/stellar"`，随后 `v228_stars_check.py --xiao "$XIAO" --dir "$v/stellar" --out "$v/v228_groups.json"`。独立重读身份、原行和有符号权重，复算坐标旋转与公共协方差。|
|旁场与来源|`v228_ngc_side.py --dir "$v/stellar" --root "$b" --out "$v/ngc5466_side.json"`，`v228_gps.py --dir "$v/stellar" --root "$b" --out "$v/gps1_flags.json"`。`v228_batch.py prep` 将 GPS 初查写作 `gps1_inputs.json`，并运行磁盘盘点。核准最终图表使用的文件名与摘要，避免混用。|
|亮端 Gaia|`v228_launch_gaia.py` 在 v2.27 运行目录调用 `v228_gaia.py --out "$v/gaia" --workers 7` 后另加 `--verify`。已有计算只复核，可用 `--xiao "$XIAO"` 明确同一原表。检查私有回执和 `gaia/gaia.json`。|

**判据固定。** 光谱主比较 `paired` 在同一身份上要求 Xiao 地基 `PM_SOURCE=DESI`、J、T 三者有效，`with_NSC` 再要求官方 NSC 两轴有限。`without_X` 只比较 J 与 T。主档观测 r 为 [21,23)，原点径向 P68 改善率为 100 × (1 − T/X)，另算模长 >20 的 T−X 尾率差。种子 228，按同一 J 位置的 HEALPix RING NSIDE=8 块成对抽样 2,000 次，所有方案同步。正下界且点值 ≥10% 才称明显，尾率差上界 ≤0 才满足更强要求。主档两轴同时检验用 0.00625、0.99375 分位和 ±0.30 mas/yr 界限。半等箱、质量位、扫描、夜数、颜色、仪器和空间变化均为预定分层，不能事后据结果筛去不利成员。DR16Q 几何反查和原标签交集分别记账。

**群体。** 保持原 15 场、固定成员和旁场，先按光度与几何选样，再评价运动。表 2 半径归一化后，目标环 0.1–1，旁场 1.6–√3.55。按观测 r 的 [19,23) 半等箱和 0.2 等颜色箱，偶数身份定脊线、奇数评价。双向 1″、次近差 >0.3″，另验 0.5″ 和 10″ 位移。两区机会各 ≥50%、目标 ≥30、净信号 >4σ 才进等团权比较。NGC 5466 固定亮暗组分别要求东向绝对偏差 <1，北向暗减亮绝对值 <0.5 mas/yr。同步参考扰动在同一连通分量内先合成，再计协方差。旁场、成员污染、网络相关和外参系统误差另述。HLC、GPS1+ 与 Gaia 的用途分开，不能合成独立暗星真值。

## 6. 仅用公开汇总复画

在同一交付提交的**独立副本**根目录运行。下列命令会在该副本生成或重写图和报告。保留核对用的原件。令 `MPLCONFIGDIR` 指向独立缓存。先核对各输入摘要、表内分母和配对回执。`v228_labelcheck.py` 复算 Xiao 原始标签中 `Gaia` 大小写的计数差，地基样本始终独立使用 `DESI` 精确匹配。

```sh
set -eu
export PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg
R="$PWD"
p="$R/scripts/v228"
export PYTHONPATH="$R/src:$p"
d="$R/results/summary/v228"
f="$R/figures/v228"
python -B "$p/v228_labelcheck.py" --summary "$d"
python -B "$p/v228_skyplot.py" --summary "$d" --out "$f"
python -B "$p/v228_pairplot.py" --root "$R"
python -B "$p/v228_repeatplot.py" --summary "$R/results/summary" --out "$f"
python -B "$p/v228_groupplot.py" --groups "$d/v228_groups.json" --direct "$d/ngc5466_direct.json" --out "$f"
python -B "$p/v228_groupreport.py" --groups "$d/v228_groups.json" --direct "$d/ngc5466_direct.json" --out "$R/reports/v228_clusters.md"
```

`paired_long.csv`、`paired_figures.json` 与 `reports/v228_qso_facts.md` 共用主配对和核验摘要。群体图表另核对同目录的 `ngc5466_side.json`、`gps1_flags.json`。重复测量图同时依赖历史 v2.27 图源。对照每张图的分母、坐标方向、单位、色标、空白区和区间。图形后端或字体不同先区分呈现差异与数值差异。新进程再读入口与独立核验表，核对资源终账。所有逐源、身份、私有配对与路径仅留在授权环境，公开提交限审过的脚本、文档、汇总、图源和科学图。


## 补充验证与终态

- `v228_equal.py` 只用已存配对和面积栅格，核算共同机会与等权留存，产生 `equal.json`。不改光谱角色。已保存的 `v228_equal.py` 和 `v228_synthesis.py` 分别对应私有计算与公开读回。
- 计算节点缺少 GPFS 的配额命令。清理前后 `v228_close.py` 读取 Lustre 实值，门限与三份清单在先。清理结束禁止重投删除。若仅恢复读回，从持久区运行上文的 `tests/runtime.py`。保留 `cold.json` 和 `cold_after.json`。复验附加私有证据用相同环境下 `python -Bu v228_evidence.py verify` 的只读清单检查，现有回执禁止覆盖。
- 仓库根运行 `python3 -B scripts/v228/v228_verify.py` 核对公开包、表内守恒、回执和七问主数。只重建数表可在隔离副本执行 `python3 -B scripts/v228/v228_synthesis.py`。原 RunKit 的哈希和程序保留在私有恢复包，不将用户任务与工作机路径公开。

### 公开包独立重绘

终检只带入公开输入汇总、历史 v2.27 读数和已交付脚本，在独立目录重建图源、图件、QSO 说明、星团说明和综合表。初次核对发现图 05 的 JSON 区间端点在不同 BLAS 配置下有末位差异。保持种子、每次抽中的块和权重不变，改为按块序求和。与原结果最大绝对差 2.23×10⁻¹⁶ 以内，图像、表中有效数字和判断均未改变。单线程与三线程配置下图 05 的七件输出逐字节一致。独立重绘后以公开包清单复核全部 138 件。验收以冻结分母和实际数字为准。
