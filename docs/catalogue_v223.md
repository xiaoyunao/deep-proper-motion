# 正式 J/W/E0 的分区读法

**推荐入口**为个人 PScratch 下项目根中的 `v2.23/release.json`。程序为 `deep_pm.catalogue_v223.Catalogue`。只有一套位置和自行。v2.12 文件提供运动和完整协方差，v2.23 文件提供可查询的索引和质量层。请使用项目运行环境，在已分配的 CPU 节点执行。首次使用先按交接记录核对根签名。不要运行旧版 release 或 finalize。

## 取一个跨零度的星表

给已有分配中的任务设置私有的 `TMPDIR`，保证有可用空间。每任务用独立路径。下例默认使用该项目的生产 Python 环境。导出文件应当不存在，按任务更换输出名。

```bash
set -euo pipefail
umask 077
base="$PSCRATCH/deep-proper-motion"
cd "$base/v2.23/run"
export PYTHONPATH="$PWD/src:$base/v2.4/code:$base/v2.2/runtime:$base/v2.3/release-85e7040/src:$HOME/projects/deep-proper-motion/.runtime"
TMPDIR=$(mktemp -d "$base/v2.23/tmp/read-${SLURM_JOB_ID:?}-XXXXXXXX")
export TMPDIR
export NCPU=8 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
"$HOME/.conda/envs/desi_env/bin/python" -B -m deep_pm.catalogue_v223 \
  "$base/v2.23/release.json" "$base/v2.23/author-wrap-stars.parquet" \
  --kind stars --box 359.90 0.10 -0.12 0.12
```

四个边界为 RA 下、上及 Dec 下、上，单位度，左闭右开，北极上边界含 +90°。RA 下界大于上界表示跨零。用 `--kind all --id "$id" --details` 读某一物理身份、成员 ID、分组和签发状态。逐次测量的位置需另用下文的 visits 读取。详细输出仅适合小范围，调用者必须保护个体数据。文件是按签发输入分片，未对每个天区单独复制文件，天区或任意 ID 的首次检索需扫描相关列。

```python
import os
from pathlib import Path
from deep_pm.catalogue_v223 import Catalogue
p = Path(os.environ['PSCRATCH'])/'deep-proper-motion/v2.23/release.json'
with Catalogue(p) as c:
    stars = c.query('stars', (359.90, .10, -.12, .12)).df()
    one = c.details(c.query('all', physical_id=stars.physical_id.iloc[0]).df())
    amended = c.query('motion').filter('pm_e**2+pm_n**2>10000').limit(1).df()
    candidates = c.query('joint', require=16).filter('r>=21 and r<22')
    print(candidates.count('*').fetchone())
```

`c.db` 提供 DuckDB 关系 catalogue、quality、sky。全域先在关系内投影、筛选或汇总，勿用整表 .df()。source 的实体键是 `physical_id`，一行一个身份。无解行的位置为有坐标成员的单位向量平均方向；reference_epoch 是可用天测时刻的中位数，没有可用时刻时为空。这类位置不能当作 J2015.5 位置或凭空传播。程序不在无运动时填零。

|入口层|口径|
|---|---|
|all / solved / unsolved|母表、status='finite'、其余保留原因|
|joint / two|scan_zone=3，实际 SDSS 与 NSC 联合；joint_multi_epoch 超过两个不同时刻，joint_two_epoch 只有两个|
|loose|joint 且 SDSS 唯一原生类型 6，或 NSC 星性中位至少 0.8。任一满足即可|
|stars|joint 且 passes=127，高质量恒星候选。并未按光谱类型去污染|
|motion|负 key_id，采用过的修订，不表示总自行超过某一数值|

## 如何解释字段

- `physical_id` 取有序化后的完整成员集合指纹。key_id、origin 保留真实查找键与原来源。运动别名及成员来源在签发的 amendments 数据库。位置在 ICRS，ra_deg、dec_deg 以度计。轴顺序为东、北，pm_e = pmra = μα*，pm_n = pmdec = μδ，单位 mas/yr，已含 cosδ。有限解的参考历元为 J2015.5。reference_epoch 采用 Julian 年。大位移传播必须做球面变换。
- `r` 优先 NSC 有效 MAG_AUTO 中位，其次 SDSS r modelMag，保留缺测。obs_gi 是校准支持的实际观测色。sd6 是原类型列表精确等于 [6]，ntypes 为类型列表长度。star 为 NSC 星性中位。pointlike 仅选择天测响应分支。competition 指竞争，edge 表示原 owner 缺失或与 origin 不同，不能将其解读成几何边界面积。scan_zone 第 0 位为已登记，第 1 位为实际扫描。main_joint 为二者均满足且联合，primary_sample 限其中多历元。
- `passes` 从最低位到第 6 位，权为 1、2、4、8、16、32、64。依次为已知 r<23.5、sd6、star≥0.8、明确无竞争、非训练、span_years≥10、双轴 σ≤10 mas/yr。空条件不通过。保留原列用于区分缺测与不通过。require 只要求指定位同时通过。与任何推荐层无关的样本仍在 all。
- `span_years` 为联合时基，sdss_runs 为实际扫描数，nsc_nights 为观测夜数，nsc_seasons 按观测时刻的 Julian 年向下取整后去重，不代表独立观测季。nfit 是拟合成员数，同夜不当作多个独立基线。run 与 night 取序列中首个早扫和首个 NSC 物理组对应的台址夜作为分组代理，缺键不填值。cam 与 bands 为仪器、波段集合，用竖线分隔。dominant_group 和 maximum_group_leverage 给出最大斜率杠杆来源与数值，reduced_mahalanobis 是拟合诊断。
- `component` 为 0–3，reference_used、holdout_reference、reference_count 为真实参考角色，held 表示原签发的单一留出身份。n_core 为核心响应曝光数，k/l/m 分别为实际使用 DCR、静态颜色及星等响应的次数，可重叠。参数、物理几何和无支持规则见[签发方法](method_v212.md)。SDSS r 不增加额外 DCR。
- `ve,cen,vn` 为东向自行方差、东北协方差和北向自行方差，单位 (mas/yr)²。pmra_error、pmdec_error 取正平方根，rho 为相关系数。major/minor 为一倍标准差的主轴长，pa_from_east_deg 从东向北为正。二维 68% 和 95% 区域分别乘 √[−2 ln(1−p)]。无解均为空。cov_roundoff 保留数值舍入标志。
- 详细模式的 cov4 为行优先的 E、μα*、N、μδ，位置单位 mas。DuckDB 用 6、16 和 8、14，Python 重排为 (4,4) 后取子矩阵 `C[np.ix_([1,3],[1,3])]`。ind_e、ind_n 累加 sdss_var、nsc_var、floor_var、photometric_var。公共分量为 shared_reference_var + direct_coefficient_var + reference_coefficient_cross，交叉项带符号。common_e/common_n 由总量减独立量得出。共同训练自包含项有条件限制。单行协方差无法恢复跨源完整协方差。
- 详细模式还返回 ids、fit_ids 和 groups 的原顺序，lineage、native_flag_words、fit_member_sha、source_checkpoint_sha、source_flags、光度来源、参考分量签名和支持。native_* 数值为同一签发文件回读核对列。查历史全字段可在独立会话使用 `unified_release_v212.open_master`。预查完整版本链，尤其是运动修订，避免缺失时退回原表。不要将 production/readout 视为全表，也不要在登录节点运行大连接。

## 群体示例

NGC 5466 的固定成员、背景及 48 份实现位于本版本私有 cluster 检查点，重放见 `accept_final_v223.cluster`。按光度和空间层固定成员，用同序号实现计算 Σwᵢdᵢ，不同源的公共项不能各自平方后除以样本量。均值的独立项取 Σwᵢ²Vᵢ，公共项取上述加权实现的样本方差。若取亮暗差，在同一计算中让亮组权重和为 −1，暗组为 +1。没有逐源响应时只能使用同天区控制及分半经验统计。

## 区域研究、群体与异常的读法

```python
# 在上例 with Catalogue(p) as c: 内使用
cone_box = (210.0, 213.0, 27.0, 30.0)
stars = c.query('stars', cone_box)
print(stars.project("r, pm_e, pm_n, pmra_error, pmdec_error, rho").limit(5).df())
# 星团周围先读未按形态、竞争和运动剪裁的样本。需另配光度成员与背景。
field = c.query('all', cone_box)
print(field.aggregate("mode, count(*) n, count_if(high_quality) kept", "mode").df())
# 高运动检索与修订身份分开，保留候选、速度向量及误差
fast = c.query('solved', cone_box).filter('pm_e*pm_e+pm_n*pm_n >= 10000')
print(fast.project('physical_id, key_id<0 as revised, competition, span_years, pm_e, pm_n').limit(5).df())
```

矩形只是读法示例。群体要求独立光度、足迹、旁场和同向公共项。用自行剪裁成员会使零点和散布自证。快速目标查询受关联选择影响，不能仅按本表建无偏速度函数。

### 组合条件和辅助关系

`require` 位权从低到高为 1 已知观测 r 且 r<23.5，2 原类型列表 [6]，4 星性中位≥0.8，8 无竞争，16 非训练，32 跨度≥10 yr，64 双轴误差均≤10 mas/yr。将需同时成立的位相加，应用于所选的 kind。未知值不会满足相应条件。保留原始连续字段和空值。完整质量检查另用以下列和关系，不把所有概念塞进同一整数。

|物理量或用途|查询与限制|
|---|---|
|运动修订、重复身份|key_id<0 是修订，别名对应修订前身份。辅助提名来源见 details 的 lineage，不能从负号推断来源、显著性或完整度|
|实际时刻与季|nfit、sdss_runs、nsc_nights、nsc_seasons、span_years、details 的 groups。nfit 不是独立时刻数。run、night 是成员列表中首个可寻址代表，非全套时刻|
|时间集中与质量|maximum_group_leverage、dominant_group、reduced_mahalanobis、cov_roundoff 分开使用。两时刻组无法单独检验线性。无解的拟合统计无定义|
|参考角色与相机|reference_used、holdout_reference、reference_count、held、component、cam、bands。按角色选留出且未训练并仅一个参考。pointlike 为响应类型，与恒星选择不同|
|校准|每一项 k、l、m 各自与 n_core 比。n_core=0 无可用核心波段，>0 时项为 0 表示无直接应用，正且小于 n_core 为部分，等于 n_core 为全部。无解为空|
|局部质量|以 floor(ra_deg % 360) + 360 × min(119, floor(60(1+sin δ))) 接 sky.cell。nprim<10 不作该格均值推断。独立 QSO 另用其验证表的天区及样本数，不向每颗星承诺绝对精度|
|光谱和来源|光谱身份保存在私有 private_quality_frozen.parquet 的 physical_id、spec、trained、confirmed。仅涵盖本次可回接并通过原始机会选择的验证源。不命中不能判作恒星|

### 恢复与回读

入口 SHA256 由同级 release.sha256 验证。开放给查询的是指向已签发分片的只读关系。单次查询核对父签发、修订、参考、分区清单及长度。详细查询按需验原桶和 J 状态。完整逐文件验签另由 deep 执行。文件损坏应从同 SHA256 保留副本恢复，对比前后签名并从新进程回读。勿用历史查询中的回退入口绕过修订。新建副本若改变了设备、inode 或时间戳，要保留原始审计记录，重新核验后另存新证据，不能直接改签旧表。

保留 v2.12 的 release、全部生产 delta、四分量 adopted、输入和所有者清单。v2.11 和 v2.10 的支持表与作用域、v2.9 的采用目录、其中 v2.8 修订库、v2.7 closure 与 origins、v2.4 登记和观测源以及运行环境仍是保留集。重建和检验还需运动原生、原标定与真实检测、光谱和外配身份、留出、历次光度锁表、同步响应及面板。运行依赖和独立复算依赖的范围不同。不要按版本号删目录。小型公开汇总只能恢复图表及统计解释，不能代替私有源表。

## 实际观测、参考与冲突证据

在同一 `with` 语句内，对不超过 32 行有限解使用下面的成员读取器。它按签发 `fit_ids` 排序并逐项核对 SDSS 的 run/camcol 或 NSC 的 exposure，保留原发布位置与误差。目标最终 J 状态和 k、L、M 可用性仍读主记录。输入位置表的 `observation_time` 为 TT MJD。读取器不重复施加色差校正，也不执行拟合。

```python
from deep_pm.accept_members_v223 import visits
raw = visits(c, one)
print(raw[["member_index", "survey", "band", "observation_time", "time_scale"]])
```

- `release.sha256` 和 `release.json` 并列。构造器检查签名、J 版本、原参考、修订库签发、分区索引和文件长度。校验所有内容用独立签名复验，日常读取不每次遍历全库。样例取出所需原始分区时再验其摘要。DuckDB 逻辑类型优先，Pandas 对有空值整型会使用可空数组。
- 正式读取依赖 v2.12 签发和四分量、v2.9/adopted 中 v2.8 运动修订、v2.7 原始身份文件和本版质量分区。旧 `open_master` 的 v2.11、v2.10、v2.9 的 trial、applicability、scope、decision、父库持久视图及其绝对外链都保留。运动提案中原生位置的并集来自原 v2.8 与 adopted 两处 native。普通检测依赖 v2.4 登记的实际 source 与 `detections.csv`，缺失原生误差时依赖已核签的扫描或对象表。重建测光项还要保留原始 field、颜色表、时刻、组映射及原始参考实现。不能单独迁移 `release.json`。
- 验收依赖光谱、单一星系留出、DR3、HLC、GPS1+、原 CMD、v2.21 观测和 v2.22 面板真实目标。表图的聚合副本足以重建公开图，不足以重做外配。受保护文件以私有 `private_dependencies.json`、原签发分片列表、外配签名、SQL 反查、面板链接和物理输入回执为准。历史辅助分析目录也不能按版本整树删。
- 父表重复检测先按检测身份分桶，检查同一声明内重复、过密声明和所有两两重合。对冲突的两方不同时收录。运动修订先收回被替换身份再增加新身份，旧归属通过 previous_id → adopted_id 留痕。验收以签发的冲突账和修订成员、当前全量物理与数字键为证。原始全巡天去混叠能力无法由这个检查证明。
- E0 完整矩阵复核见[回执](../results/summary/v223_verification.json)。17,836 个分片的 518,647,598 份矩阵对角均正且有限。归一后最大不对称 2.9232 × 10⁻¹³。Cholesky 不通过的批按对称化本征值复查，24 例最低值非正且 ≥ −10⁻¹⁰。此数是该回退路径的计数，不等于全部协方差舍入标志。未删行或改误差。
