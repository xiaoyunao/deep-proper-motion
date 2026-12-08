# v2.5 全源研究与资源账本

本阶段由 `3b94c70` 的交接启动。科研基线仍为 `54c9ce5` 的 18,110 个来源块、85,860,706 个唯一推荐解和全域归属回执。计算目录是 `$PSCRATCH/deep-proper-motion/v2.5`，上一阶段目录只读。旧生产的 38.557 计费 CPU 节点小时已结算，本阶段共享累计上限的余额为 9.443 节点小时。

## 一次排队与逐阶段接续

`scripts/v25-submit.py` 读取同一账本，按 `sacct` 结算失败、取消和已消耗资源，按已派发的时限预留资源。共享节点按 CPU 或内存的较大份额计预算，末尾留 0.25 节点小时供读出和交付。所有 worker 使用明确的不可变 checkout 和分配 CPU，BLAS 为单线程。

| 阶段 | 首批读取和预算口径 | 扩展依据 |
|---|---|---|
| 母表与差额 | 96 块 NSC 全形态别名和确切成员链接，另一次完整 Xiao FITS 与冻结表的同足迹边际计数 | 按别名和原生检测签名，先汇总身份歧义。不能将不同母表的边际差当作缺测源数 |
| 暗端退出 | 在同一 22–22.5 和 22.5–23 HLC 机会母样本核对实际逐历元候选、质量和参考支持 | 已检出、已标准化、可用和最终目录各级分开 |
| 缺失有限解 | 八个预选核心试跑，复用完整物理参考图和 v2.4 已使用检测的排他约束 | 以真实每块输入量、运行时间、RSS 和新增有限解数量决定是否扩展 |
| 零点与 DCR | 40 个跨度预选核心的留出星系自由 PM；排除跨两个样本重复的 DECam g 曝光 | 先核对有方向色项信号。正式 M1 一次比较须联合传播参考和色项，并使用独立 QSO、亮恒星和 HLC |
| DR4 | 每 45° 经度带最多一个固定元数据区，真实 TAP 查询和账号无关的逐圈缓存 | 按实测吞吐和同一可靠性判据决定批量覆盖。小区率只描述该小区 |
| 科学图 | 在计算节点一次生成冻结分布和密度，从公开聚合绘图 | 完整 PDF、300 dpi PNG、页内字体、实际分母和输入 SHA256 |

首发请求的时限和内存折算总上界小于 2 节点小时。用于规模对照的历史运行是 14.866 计费节点小时完成 18,110 块源拟合，输入 2,218.40 GiB。若缺失拟合计算成本接近该次全规模处理，9.443 节点小时无法支持全量重复拟合。后续只派发未完成工作，并用先导实耗给出新增预算需求。当前 PScratch 查得 17.47/20 TiB，运行时现场重查配额。

在 NERSC 登录节点登记单步作业。各 shell 变量由实际私有配置确定。

```bash
work="$PSCRATCH/deep-proper-motion/v2.5"
baseline="$PSCRATCH/deep-proper-motion/v2.4"
python "$checkout/scripts/v25-submit.py" "$work" alias-pilot 8 24 35 \
  "$checkout/scripts/v25-worker.sh" "$checkout" source_inventory_v25 \
  "$baseline" "$work" --workers 8 --pilot
```

同一阈值下的完整笛卡尔队列按核心下标注册。绘图入口 `python -m deep_pm.paper_figures_v25` 只读三份去标识汇总。其输出路径需指定版本独立目录。

## 拟发布字段和可审计状态

| 字段 | 含义 |
|---|---|
| `source_key` | 最终全域唯一物理身份。NSC、SDSS、Xiao 原发布身份与确切成员连接保留为多对多候选证据 |
| `pm_solution_mode` | `joint_multi_epoch`、`joint_two_epoch`、`nsc_only`、`no_solution` |
| `solution_provenance` | v2.4 原有盲解、新有限拟合、官方 NSC 单独引用，或空 |
| `reference_epoch`, `position_deg`, `pm_icrs_masyr`, `covariance` | 拟合状态为 J2015.5，ICRS 协方差为东位置、东自行、北位置、北自行，单位 mas 与 mas/yr。仅目录位置须保留自己的原始历元 |
| `v24_recommended`, `reference_used` | 原推荐目录身份和独立标定用途 |
| `status` 与 `quality_flags` | 互斥的主状态及可并存质量，保留缺测、混叠、低时基、形态和形式误差 |
| `time_baseline_yr`, `residual_dof`, `detection_ids`, `physical_groups` | 实际支持、残差自由度、成员及公共参考追溯 |

归属冲突和曾与旧成员争用的测量须核对；在身份归并前，候选行数只描述处理阶段。逐源和候选回执留 PScratch。公开汇总限科学分母、分层统计和来源签名。
