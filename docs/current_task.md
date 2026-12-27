# v2.23 · 2026-12-27 正式交付

[读取 v2.23/release.json](catalogue_v223.md) · [结果](../reports/experiment_A_v2.23_catalogue_acceptance.md) · [P0–P5 签收](progress_v223.md) · [复读与终账](../reports/v223_audit.md)。v2.12 签发 J / W / E0，v2.22 定版，v2.23 验收。已完成清理、终验及历史重建，当前只读，禁止自动重放旧操作或扩展新任务。未核实完整持久副本。以下保留历史决定。

# 2026-12-27 | v2.22 定版并关闭

[中文报告](../reports/experiment_A_v2.22_final_choice.md) · [复算](method_v222.md) · [最终配置](../results/summary/v222_solution.json)。P0/P1/P2 与重放已结束。保留 J/W/E0。无本轮作业在途，不追加选型、同类样本或全域计算，不改论文。

# 2026-12-27 | v2.21 结束

[结论](../reports/experiment_A_v2.21_main_solution.md) · [明细](../reports/v221_science_tables.md) · [复算](method_v221.md)。四格、真实星团、外测、运动注入和选定样本核验已完成。J + W 保持，T 未通过替换保护。无在途本轮作业，无待启动全域更新。后续须另定范围。

## 2026-12-27 · v2.20 同源校准核验已完成

[中文报告与四组图](../reports/experiment_A_v2.20_matched_calibration.md) · [完整数表](../reports/v220_science_tables.md) · [可复算口径](../docs/method_v220.md) · [账本](../results/summary/v220_ledger.json)

在 19 个开发块和 36 个评价块完成固定成员比较。已有 g/r 折射项有用，改用恒星响应未取得可迁移自行收益。地基单独只能定两端相对星等响应。自由星网保留注入的真实运动，但相对同域星系重解的群体增益未分辨。当前采用 v2.12 J + W，保留历史 T 负结果。暗端零点和覆盖未达认证线。此次样本已披露。下一步仅供作者核阅，如需新验证优先独立暗星和更大孔径分半样本，不触发全域重算、正文修改或清理。

## 2026-12-27 · v2.19 正式 J + W 定稿

[最终报告](../reports/experiment_A_v2.19_release_review.md) · [论文数字](../reports/v219_paper_changes.md) · [图件与分母](../reports/v219_figure_facts.md) · [群体运动](../reports/v219_groups.md) · [选用指南](../reports/v219_user_guide.md) · [复核凭据](../results/summary/v219_proof.json)

正式 v2.12 入口及成员不变，主区联合 270,734,256，其中多历元 262,680,024。主区联合多历元在 21–22、22–23 等共同光谱 QSO 上相对 Xiao2025 地基 P68 改善 10.09%、14.78%。双历元落后，不能合并宣传。39 块一次终验确认 T 可减小部分共同位置场误差，但最暗档零点、误差覆盖、空间分量和双端独立性不支持全域替换。Gaia 曝光试验停止。本篇选择结束，无全域重算、清理或正文编辑。以下按时间保留历史。

## 2026-12-27 · v2.18 固定 T 的误差与暗星检验完成

[科学报告](../reports/experiment_A_v2.18_fixed_T.md) · [三组科学图](../reports/v218_figure_facts.md) · [验收表](../reports/v218_science_tables.md) · [同场暗星对照](../reports/v218_faint_tables.md) · [方法](method_v218.md) · [预登记](protocol_v218.md) · [资源](../results/summary/v218_ledger.json)

保留 v2.12 J 为唯一生产入口，T 暂不全域采用。三批 180,029 条 T 的自行和协方差复现无差异。追加 36 块、177,954 条轨迹。QSO 21–22 等 P68 改善 8.89%，22–23 等仅 0.80% 且区间跨零。HLC 双侧 22.5–23 等 889 星北差 J +2.24、T +2.69 mas/yr，双方都在 23–23.5 等的外表配对为零。亮星等效底噪可解释部分误差偏宽，统一底噪与同夜项均未通过。CPU 计费 0.108767 节点小时，GPU 0，队列为空。

下一步如获安排，优先检验同曝光空间公共误差的跨区可预测性，并寻找独立早期位置和同场暗星零点对照。当前四批均已披露，不能再作新调参后的独立验收。保留历史、原生产参考及缓存。以下为历史记录。

## 2026-12-26 · v2.17 统一参考架与局部位移检验完成

[科学报告](../reports/experiment_A_v2.17_anchored_local.md) · [三组科学图](../reports/v217_figure_facts.md) · [同源验收表](../reports/v217_science_tables.md) · [方法](method_v217.md) · [预登记](protocol_v217.md) · [资源](../results/summary/v217_ledger.json)

唯一生产主表继续为 v2.12 J。下一版首选候选为 T。J 固定大尺度参考，T 在共同天球节点上加入星系局部残差和 0.45° 保护带。12 场移窗通过，44 块新样本中 21–22、22–23 等 QSO 的 P68 相对 J 降低 15.50%、4.70%，主尺度 QQ 相关由 6.83 降到 0.60 (mas/yr)²。两档零点点估计在目标范围，区间仍越界，23 等以暗和外部恒星未通过。亮端误差偏宽。使用 0.129861 计费 CPU 节点小时，无在途、无全域更新、无历史数据删除。

如继续，冻结 T 点值，先检查独立扫描及夜下的条件误差和留出星系、恒星的差别。另寻观测独立且暗端支持足够的验证，避免在已披露样本上选参。下文是历史记录。

## 2026-12-26 · v2.16 局部参考网、空间误差与星团验证完成

[科学报告](../reports/experiment_A_v2.16_local_frame.md) · [验收表](../reports/v216_science_tables.md) · [实际方法](method_v216.md) · [登记](protocol_v216.md) · [资源](../results/summary/v216_ledger.json)

保留 v2.12 J。开发 82,741、新选及应用 67,979 条固定轨迹已读出。新天区两档 QSO 的 P68 降低 8.69%、3.06%，0.05°–0.5° 的 QQ 相关 6.26→1.93 (mas/yr)²。暗档北偏 +0.438 mas/yr，跨分区跳变和亮星覆盖未通过。Gaia 联合网没有稳定增益，NGC 5466 的空间配平亮暗差模变化区间跨零。双端均新样本为零。没有重算全天、修改论文或清理历史资料。

不采用 L、联合参考或替代底噪。后续若继续，优先检验统一大尺度约束下跨区同源跳变能否低于 0.30 mas/yr，并补充独立观测组和成员外部参照。本次样本今后仅作开发与复查。以下为历史记录。

## 2026-12-26 · v2.15 局部网络与点源响应验证完成

[中文报告](../reports/experiment_A_v2.15_network_response.md) · [数值与区间](../reports/v215_science_tables.md) · [方法](method_v215.md) · [预设](protocol_v215.md)。唯一生产入口保留 [v2.12 J](method_v212.md)。不重算全域、不改论文。

80 个新来源块。单换局部网络使两档 QSO 径向 P68 降低 6.81%、2.85%，同网换 G 星系响应未进一步降低。i 的恒星天顶趋势显著减弱，暗端外表自行未一致改善。完整 G 的北偏和局部 J 的覆盖未达预设。节省核时，结束本轮，不清理数据。本次目标已读出。未来如有新独立组合，优先用固定 J 响应检查参考网接缝、弱组稳定性、末端零点与覆盖。下文为历史记录。

## 2026-12-26 · v2.14 局部独立验证完成

[报告](../reports/experiment_A_v2.14_calibration_frame_resolution.md) · [图注](../reports/v214_figure_facts.md) · [结果表](../reports/v214_science_tables.md) · [方法](method_v214.md) · [资源](../reports/v214_resources.md)。保留 [v2.12 J](method_v212.md) 作为唯一签发入口，不更改论文。

从 4c07bbc 继续的局部实验已收束。参考[协议](protocol_v214.md)和[逐项终验](../results/summary/v214_science.json)。维护既有 J，不启动生产，不清理历史。以下为历史记录。

# v2.13 · 2026-12-13

[局部科学验证](proper_motion_v213_stellar_calibration.md) · [协议](protocol_v213.md)。[结果](../reports/experiment_A_v2.13_stellar_calibration.md)。当前生产保持 v2.12 J，以下为历史记录。

# v2.12 · 2026-12-13

[Task](proper_motion_v212_calibration.md) · [Prospective decision](protocol_v212.md) · [Resource bounds](production_v212.md) · [Response evidence](../reports/v212_terms.md)

Complete. Use the [one signed J catalogue](method_v212.md) and [results](../reports/experiment_A_v2.12_unified_calibration.md). [Science tables](../reports/v212_science_tables.md) · [Figures](../reports/v212_figure_facts.md) · [Receipt](../results/summary/v212_release.json) · [Budget](../results/summary/v212_resource_final.json). Prior references and manifests are immutable dependencies. Earlier tasks below are historical.

# v2.11 · completed 2026-12-13

[Task](final_chromatic_v211.md) · [Protocol](protocol_v211.md) · [Access](final_method_v211.md) · [Result](../reports/experiment_A_v2.11_final_chromatic.md) · [Scientific figures](../reports/v211_figure_facts.md)

C0 retained. No production recalibration. Older task entries are historical.

# v2.10 · 2026-12-13

[Task](codex_chromatic_closure_and_figures_20261213.md) · [Locked protocol](chromatic_protocol_v210.md) · [Method and master](closure_method_v210.md) · [Report](../reports/experiment_A_v2.10_chromatic_closure.md) · [Band tables](../reports/v210_band_tables.md) · [Figures](../reports/v210_figure_facts.md) · [Receipts](../results/summary/v210_release.json)

Keep C0 and the v2.9 identities. The new coupled solution was evaluated once on fresh QSO. It reduced the measured field but did not pass every adoption condition. No conditional production. No manuscript edits.

# v2.9 completed · 2026-12-13

The [task](chromatic_calibration_20261212.md) superseded the earlier freeze. The [registered comparison](chromatic_protocol_v29.md) supported retaining C0. Motion control expansion, adoption, same-master validation and export are complete.

[Scientific report](../reports/experiment_A_v2.9_chromatic.md) · [Query](chromatic_release_v29.md) · [Figure facts](../reports/v29_figure_facts.md) · [Numbers and input hashes](../results/summary/v29_science_changes.json)

The following task is archived. Do not resubmit it or change the manuscript.

# Historical task — v2.8 publication completion

## Completed scientific result

Science anchor: **f4aaecac9132249feac98791d3d1bb8593521cc4**, branch **experiment-a-v2.7-unified-main**, 12 December 2026.

The full registered footprint has one morphology-neutral main catalogue with 902,927,408 rows and 518,650,953 finite proper motions. The release integrates 254,942 accepted motion solutions and preserves earlier identities as aliases. The saved DCR endpoint now has its complete denominator and decision. C0 remains adopted. The independent SDSS r zenith-directed magnitude experiment also retains C0.

Read:
- [Systematic scientific review](../reports/review_v28_20261212.md).
- [Complete next-stage prompt](next_stage_v28_publication.md).
- [Implemented method and sample hierarchy](current_method_and_samples.md).
- [v2.8 science report](../reports/experiment_A_v2.8_calibration_and_motion.md) and [same-master tables](../reports/v28_same_master_science_tables.md).
- [Main-catalogue access](motion_acceptance_v28.md) and [release receipt](../results/summary/v28_release.json).

## One bounded completion stage

1. Register and execute one adequately powered fixed negative-control exposure for existing 300–1,000 mas/yr candidates; retain the current 1% criterion, proposal population and fit rules. Update only accepted affected memberships in the sole master.
2. Give motion opportunities their exact native-quality meaning and summarize distinct-target recovery limits from retained evidence.
3. Rejoin existing HLC/GPS1+ uncertainty and mode fields for an error-aware external readout beside the original positional and fixed-vector statistics.
4. Correct survey-aware diagnostic morphology labels; update only affected small aggregates.
5. Finish the actual-support baseline and informative HPM recovery figures, verified schema, epoch access and portable release specification.
6. Deliver one consolidated factual scientific/figure change manifest, resource ledger and cleanup accounting.

The full prompt defines the statistics, evidence and stopping point. Preserve C0, the galaxy selection and full-parent rules. No global reference/all-source fit or new colour/magnitude model belongs to this task.

## Resources and storage

Last reconciled regular usage: **8.161351996527777 / 24 node-hours**. Remaining recorded regular authorization: **15.838648003472223 node-hours**. Conditional calibration allowance: **24 hours, 0 used**, tied to its original adoption condition. Reconcile actual live parents before work, price the complete stage and retain delivery capacity. The existing regular balance permits routine authorized continuation.

Verified cleanup has reclaimed **919.45 GiB**. Continue exact-path cleanup of unused terminal intermediates while preserving current dependencies, reference/draws, native membership and validation evidence. An old directory name does not establish obsolescence.

## Paper ownership

The assistant has prepared [the first scientific manuscript](../paper/manuscript.md), with [references](../paper/references.bib) and [the editorial/evidence record](../paper/README.md).

**The assistant writes the paper. Codex only processes data, validates results, prepares factual tables and plots scientific figures. Do not write or edit manuscript prose.** Return the final numerical changes and figure-source manifest to support the assistant's revision.

Follow [the permanent Xiao2025 figure standard](paper_figure_style.md). Keep real science on NERSC Slurm and private data on NERSC.
