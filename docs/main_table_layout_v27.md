# v2.7 唯一地基自行主表字段

每个闭合物理源一行。物理源身份沿用可验证的历史身份及成员证据，新轨迹与旧成员的关系保留 lineage。排序和归属依据 J2015.5 ICRS 坐标，跨核心读取允许共享检测，通过身份归并消除重复。测量成员的真实 ID、备择关联、已知 `r ≥ 23.5` 输入状态及邻源证据保留在 PScratch 账本。

最终版本覆盖 18,110 个登记来源及 903,202,532 个闭合物理源。NERSC 上的只读 DuckDB 文件为 `$PSCRATCH/deep-proper-motion/v2.7/main-production/closure/master.duckdb`，公开发布清单提供数据库、参考及科学汇总的 SHA。数据库视图引用同一 PScratch 目录的原始分片，使用时保留已有目录结构。可在已获批的计算节点用 DuckDB 打开该数据库并查询 `master`，逐源数据保留在 NERSC。[最终发布清单](../results/summary/v27_production_release_summary.json)

| 字段 | 含义 |
|---|---|
| `physical_id`, `fit_member_sha`, `origin`, `owner`, `lineage` | 关联检测集与拟合检测集各自的 SHA、计算来源和参考历元的唯一归属。保留可核验的历史成员关系。 |
| `ownership_status` | 形式参考历元位置位于现有足迹内时按实际格子归属。外推位置落在足迹外的已闭合物理源保留在主表，用原观测来源记账，并标识为足迹外形式位置。该状态及观测时基共同说明单巡天短时基外推的局限。 |
| `ra_deg`, `dec_deg`, `reference_epoch` | 标准 ICRS 位置，参考历元 J2015.5。仅有一个位置的源提供实际位置历元与状态。 |
| `pmra`, `pmdec`, `cov4` | 东向 `mu_alpha_cos_delta` 及北向 `mu_delta`，单位 mas/yr。4×4 协方差按局部 α*（mas）、东向 PM、局部 δ（mas）、北向 PM 排列。斜率不可辨识时 PM 与相应协方差为空。 |
| `mode`, `status`, `source_flags` | 联合多历元、联合两历元、NSC-only、SDSS-only 和位置记录。缺参考、时基不可辨识和身份不确定分别报告。有竞争的备择轨迹保留于关联账本。 |
| `r`, `magnitude_source`, `photometric_system`, `phot_n`, `mag_status` | 源级观测 r、测光口径与有效次数。NSC MAG_AUTO r 中位优先，SDSS modelMag r 中位补缺。选择为已知 r<23.5 或 r 缺测。另保留测量误差中位数及仅有测光的 r 测量数。 |
| `ids`, `fit_ids`, `groups`, `bands`, `instruments` | 关联成员与天测成员的原生检测编号、物理观测组和实际仪器波段组合。 |
| `sdss_runs`, `nsc_nights`, `nsc_seasons`, `span_years`, `nsc_span_years`, `maximum_group_leverage` | 实际时间支持和最大斜率影响组占比。SDSS 每个物理 run 保留 r。NSC 采用合格单曝光和当地观测夜。 |
| `reference_model_sha`, `reference_used`, `holdout_reference`, `reference_count`, `chromatic_support` | 实际公共参考图内容签名、训练/留出角色和残余色项应用域。 |
| `covariance_convention`, `sdss_var`, `nsc_var`, `floor_var`, `shared_reference_var` | 条件 4×4 协方差的公共项说明及两轴自行方差分量。认证训练重合的源保留自包含近似说明。 |
| `median_nsc_class_star`, `sdss_native_types`, `native_flag_words`, `has_neighbour_competition`, `reduced_mahalanobis` | 原生形态、检测质量位、近邻竞争和实际稳健拟合统计。 |
| `policy_sha`, `adopted_model_sha`, `source_checkpoint_sha` | 生成或复用源的完整选择、模型和阶段签名。复用需要相同的真实输入、物理组和相关实现。 |

已测的四整核试验验证了完整协方差、星等判据和固定成员点值。全域主表的验收还包括实际物理重复闭合、无解状态、公共参考图版本一致性，以及与实际共同足迹绑定的面积。四整核结果留在试验目录。[整核读回](../results/summary/v27_replay_cost_and_parity_summary.json)
