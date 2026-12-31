# v2.29 复核与恢复

研究分支 experiment-a-v2.7-unified-main，输入提交 8dcc5ee352a476fb60d4f8458c313d7ee937b113。任务包指纹及封签见 [进度](progress_v229.md)。原始和逐源结果限授权环境。核验程序不渲染图像。无须为读表提交新的计算。

## 干净目录数值验收

Python 3、NumPy、Pandas。取同一提交的 scripts/v229 和 results/plot_data/v229 即可。下列命令不会打开逐源文件，任一失败均需检查版本或数据完整性。

```bash
set -eu
D=results/plot_data/v229
for check in verify_public zero_tables zero_contrast groups_digest groups_public fields_check fields_stress
do
  python3 -B "scripts/v229/$check.py" "$D"
done
```

验收包括文件集合、逐表字节和 SHA256、CSV 行数、隐私字段、母集与互斥流向、差分、超尾出入、分箱、零点、直接协方差、星团重抽及五折场预测。七个固定输入另以包内原校验程序复验。下面两项历史再计算使用仓库中固定的底表，天球格计算另需 healpy，输出写入全新临时目录。

```bash
python3 -B scripts/v229/check_v229.py .
out=$(mktemp -d)
python3 -B scripts/v229/fields_repeat.py . "$out"
python3 -B scripts/v229/zero_sky.py . "$out"
cmp "$out/06_repeat.csv" "$D/06_repeat.csv"
cmp "$out/03_geometry_sky_grid.csv.gz" "$D/03_geometry_sky_grid.csv.gz"
cmp "$out/03_geometry_sky_covariance.csv" "$D/03_geometry_sky_covariance.csv"
```

跨库版本 gzip 头或末位浮点可能不同，先核 CSV 解析值。此次以上三表在原环境字节相同。若从授权汇总构建新交接目录，先核上游再生成派生表。zero_tables.py 和 zero_contrast.py 的 --prepare、groups_digest.py 和 groups_public.py 的 --emit 仅用于初次整理。make_manifest.py 以排他方式新建清单，不能用重建清单掩盖既有包不一致。

## 私有环境的来源与复验

使用现有 NERSC 科学环境及 Python、PyArrow、NumPy、SciPy、Pandas、DuckDB、Astropy、healpy 等原版本。原科学模块来自 v2.27 及其引用的 v2.26 至 v2.23 和旧输入运行库，v2.28 的 v228_* 与 test_v228_pairs 在导入路径内。入口、线程、缓存隔离及路径顺序见 worker.sh。保留 pinned 输入、原日志、意图、计费、源码 SHA 和运行环境。依赖如下。

1. v2.4 原光谱地基配对 private_final_spectral_pairing 及单曝光；v2.6 matterhorn_nominal、incremental_three；v2.9 签发继承的 private_spectra；v2.12 private_confirm；v2.23 质量与母表；v2.27 release 及同序参考扰动；v2.28 census、geometry、area、stellar、gaia、cluster、trial、冷验和七表。路径在 attr_freeze.py、zero.py、zero_visit.py、fields_pilot.py 和 groups.py 中按版本组合。检测源路径依原 registry，不能从核号推测。
2. 授权区位于个人 PScratch 的 deep-proper-motion/v2.29，run 下有执行版本、kit 原件和 frozen 基线，输出在同级 attr、public 及各私有子树。环境需给 DPM_ACCOUNT、DPM_QUOTA_PROJECT、DPM_ARCHIVE、DPM_ENV_BIN、DR16Q、XIAO。已确认无关的并发工程路径在公开版以可选 DPM_VERIFIED_OTHER_PREFIX 代替，默认不排除未知工作。Mac 的旧暂存位置按原目录相对寻址，私人清单与执行原件不上传。
3. submit.py status 只读查账并在私有区追加回执。父单按 jobs、intent、bills.jsonl、每单源码指纹及子命令输出核查。禁止删锁重跑或把任一已成功子结果当缺失。worker.sh 在共享节点串行申请不同父单，同一父单用 queue.sh 并行，退出码按子任务合并。阶段参数依次为分钟、物理核、额外 GiB、额外目录项，先查授权和当前负载。以下是历史命令说明，已结账，不是待提交清单。

|阶段|submit.py 后的参数|成功产物与顺序|
|---|---|---|
|检查|pilot 12 10 4 210、pilot2 12 12 5 100|签发角色、旧索引、200 片、清单。以实际父单为准|
|冻结|primary 14 18 6 145|冻结机会、角色、十五团及签发冷读|
|全量索引|full 22 24 11 350|空间反查、物理键和 221 场。只查索引与缓存，无新自行拟合|
|依赖补齐|decisions 15 16 6 180|在 v2.27 运行目录读原计划，原生访次、位置响应、天空复核和盘点|
|回接|lineage 16 16 6 180|分类、第二实现和 56 块访次|
|评价|measure 13 10 2 80|空间留出、分层、历史文件族和位置闭合|
|保全|gates2 10 4 1 50、closure 15 11 4 128|以历史回执为准。公开 closure 仅保留独立读回与原测量分量核验，不执行删除|
|分量|finalsplit 4 4 1 44|191 条记录拆分、无新增干预|

清理前另有 gates 10 4 2 90、finish 15 11 4 128 两次未通过前置检查，均未删除。历史失败原因和成功替代参见 [终账](../reports/v229_storage.md)。公开包装器移除过早的重复访次尝试、早期分类调用和一次性删除动作，原脚本执行时的各单 SHA 仍在授权区。清理代码仅供审计，不是通用删除入口，旧回执不能授权新路径。实际删除前单独取得归属、引用、独立副本和使用状态，删除后冷读逐字节校验。不得在签发区改路径模拟故障。

在已授权计算节点的原 worker 环境中，下面是最小科学复验，前提是所有私表和角色均存在。不得在登录节点直接运行。

```bash
cd "$k"
python -Bu attr_check.py
python -Bu check_v229.py frozen --frozen "$v/attr/frozen.csv.gz" --classified "$v/attr/classified.csv.gz"
python -Bu zero_verify.py
python -Bu groups.py verify
python -Bu fields.py verify
```

上述过程读取逐源键但只向公开包交付合规聚合。原版中间表属私有证据。核对公开数字不需要再次申请机时。另见 [P2c 复核与局限](fields_reproduction_v229.md)。
