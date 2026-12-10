# v2.7 唯一地基自行主表字段

每个闭合物理源一行。物理源身份沿用可验证的历史身份及成员证据，新轨迹与旧成员的关系保留 lineage。排序和归属依据 J2015.5 ICRS 坐标，跨核心读取允许共享检测，通过身份归并消除重复。测量成员的真实 ID、备择关联、已知 `r ≥ 23.5` 输入状态及邻源证据保留在 PScratch 账本。

| 字段 | 含义 |
|---|---|
| `physical_id`, `member_sha256`, `owner` | 源、采用的物理检测集合以及参考历元的唯一归属。不同归档的编号作为对应关系。成员变化保留旧新 lineage。 |
| `ra_deg`, `dec_deg`, `reference_epoch` | 标准 ICRS 位置，参考历元 J2015.5。仅有一个位置的源提供实际位置历元与状态。 |
| `pmra`, `pmdec`, `cov4` | 东向 `mu_alpha_cos_delta` 及北向 `mu_delta`，单位 mas/yr。4×4 协方差按局部 α*（mas）、东向 PM、局部 δ（mas）、北向 PM 排列。斜率不可辨识时 PM 与相应协方差为空。 |
| `mode`, `status`, `flags` | 联合多历元、联合两历元、NSC-only、SDSS-only；另收录物理身份确认但不可解的源。缺参考、时基不可辨识和身份不确定分别报告。有竞争的备择轨迹保留于关联账本。 |
| `select_mag`, `magnitude_source`, `photometric_system`, `phot_n`, `mag_unknown` | 源级观测 r、测光口径与有效次数。NSC MAG_AUTO r 中位优先，SDSS modelMag r 中位补缺。选择为已知 r<23.5 或 r 缺测。 |
| `members`, `n_sdss_run`, `n_nsc_night`, `n_nsc_season`, `span_yr`, `largest_group_leverage` | 采用的原生测量编号、物理观测组、波段、持时与独立支持。SDSS 每个物理 run 的 r 一次；NSC 使用有效单曝光和当地观测夜。 |
| `reference_component`, `reference_sha256`, `reference_used`, `chromatic_support` | 实际采用公共参考图、参考训练/留出角色和残余颜色应用域。相同参考分量的点解及公共扰动对应同一版本。 |
| `shape_native`, `native_flags`, `crowding`, `historical_long_joint` | 原生形态、检测质量位、纯近邻/可能混叠，以及历史分析子集标签。 |
| `target_policy_sha256`, `model_sha256` | 生成或复用源的完整策略签名与采用模型。复用需要相同真实成员、参考图、模型与相关代码定义。 |

已测的四整核试验验证了完整协方差、星等判据和固定成员点值。全域主表的验收还包括实际物理重复闭合、无解状态、公共参考图版本一致性，以及与实际共同足迹绑定的面积。四整核结果留在试验目录。[整核读回](../results/summary/v27_replay_cost_and_parity_summary.json)
