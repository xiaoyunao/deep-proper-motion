# 正式 J/W/E0 的分区读法

**推荐入口**为个人 PScratch 下项目根中的 `v2.23/release.json`。程序为 `deep_pm.catalogue_v223.Catalogue`。只有一套位置和自行。v2.12 文件提供运动和完整协方差，v2.23 文件提供可查询的索引和质量层。请使用项目运行环境，在已分配的 CPU 节点执行。首次使用先按交接记录核对根签名。不要运行旧版 release 或 finalize。

## 取一个跨零度的星表

给已有分配中的任务设置私有的 `TMPDIR`，保证有可用空间。每任务用独立路径。下例默认使用该项目的生产 Python 环境。导出文件应当不存在，按任务更换输出名。

```bash
umask 077
base="$PSCRATCH/deep-proper-motion"
cd "$base/v2.23/run"
export PYTHONPATH="$PWD/src:$base/v2.4/code:$base/v2.2/runtime:$base/v2.3/release-85e7040/src:$HOME/projects/deep-proper-motion/.runtime"
export NCPU=8
"$HOME/.conda/envs/desi_env/bin/python" -B -m deep_pm.catalogue_v223 \
  "$base/v2.23/release.json" "$base/v2.23/author-wrap-stars.parquet" \
  --kind stars --box 359.90 0.10 -0.12 0.12
```

四个边界为 RA 下、上及 Dec 下、上，单位度，左闭右开，北极上边界含 +90°。RA 下界大于上界表示跨零。用 `--kind all --id "$id" --details` 读某一物理身份和原始成员。详细输出仅适合小范围，调用者必须保护个体数据。文件是按签发输入分片，未对每个天区单独复制文件，天区或任意 ID 的首次检索需扫描相关列。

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

`c.db` 提供 DuckDB 关系 catalogue、quality、sky。全域先在关系内投影、筛选或汇总，勿用整表 .df()。source 的实体键是 `physical_id`，一行一个身份。无解用本行位置与 reference_epoch。不要把初次发现位置当成 J2015.5 位置。程序不在无运动时填零。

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
- `span_years` 为联合时基，sdss_runs 为实际扫描数，nsc_nights 为观测夜数，nsc_seasons 为观测季数。nfit 是拟合成员数，同夜不当作多个独立基线。run 与 night 取序列中首个早扫和首个 NSC 物理组对应的台址夜作为分组代理，缺键不填值。cam 与 bands 为仪器、波段集合，用竖线分隔。dominant_group 和 maximum_group_leverage 给出最大斜率杠杆来源与数值，reduced_mahalanobis 是拟合诊断。
- `component` 为 0–3，reference_used、holdout_reference、reference_count 为真实参考角色，held 表示原签发的单一留出身份。n_core 为核心响应曝光数，k/l/m 分别为实际使用 DCR、静态颜色及星等响应的次数，可重叠。参数、物理几何和无支持规则见[签发方法](method_v212.md)。SDSS r 不增加额外 DCR。
- `ve,cen,vn` 为两轴自行方差、协方差和北向方差，单位 (mas/yr)²。pmra_error、pmdec_error 取正平方根，rho 为相关系数。major/minor 为一倍标准差的主轴长，pa_from_east_deg 从东向北为正。二维 68% 和 95% 区域分别乘 √[−2 ln(1−p)]。无解均为空。cov_roundoff 保留数值舍入标志。
- 详细模式的 cov4 为行优先的 E、μα*、N、μδ，位置单位 mas。DuckDB 用 6、16 和 8、14，Python 重排为 (4,4) 后取索引 [1,3] 子矩阵。ind_e、ind_n 累加 sdss_var、nsc_var、floor_var、photometric_var。公共分量为 shared_reference_var + direct_coefficient_var + reference_coefficient_cross，交叉项带符号。common_e/common_n 由总量减独立量得出。共同训练自包含项有条件限制。单行协方差无法恢复跨源完整协方差。
- 详细模式还返回 ids、fit_ids 和 groups 的原顺序，lineage、native_flag_words、fit_member_sha、source_checkpoint_sha、source_flags、光度来源、参考分量签名和支持。native_* 数值为同一签发文件回读核对列。查历史全字段可在独立会话使用 `unified_release_v212.open_master`。预查完整版本链，尤其是运动修订，避免缺失时退回原表。不要将 production/readout 视为全表，也不要在登录节点运行大连接。

## 群体示例

NGC 5466 的固定成员、背景及 48 份实现位于本版本私有 cluster 检查点，重放见 `accept_final_v223.cluster`。按光度和空间层固定成员，用同序号实现计算 Σwᵢdᵢ，不同源的公共项不能各自平方后除以样本量。均值的独立项取 Σwᵢ²Vᵢ，公共项取上述加权实现的样本方差。若取亮暗差，在同一计算中让亮组权重和为 −1，暗组为 +1。没有逐源响应时只能使用同天区控制及分半经验统计。
