# 当前任务已完成

2026-12-12 全域运动成员已签发。采用原生坏测量修复后的 C0、每个 SDSS 物理 run 的 r 位置、全部合格 NSC 波段与 J2015.5 四参数地基自行。18,110 个来源共 902,927,408 个唯一主表身份，518,650,953 个有限自行。254,942 个运动解替换 530,066 个旧身份；其中 249,264 个为归并。独立亮端 100–300 mas/yr 档从 3,066/42,252 恢复至 26,254/42,252。21–22 等 HLC 同速度档从 9/131 升至 97/131。最暗档的外部恒星精度仍缺足够独立样本。

本轮常规新增计费 8.161352 / 24 CPU 节点小时，历史累计 53.894926；色差模型未获采用，条件额度支出为零。 后续科学使用可优先选择长时基联合源。超过 300 mas/yr 的候选、局部源类零点及普通地区极暗恒星仍需要更具约束力的独立观测。当前登记生产与核验作业已全部终止。 [主表签发](../results/summary/v28_release.json) · [中文报告](../reports/experiment_A_v2.8_calibration_and_motion.md) · [论文图与来源](../figures/v28_production/figure_sources.json)

---

以下为保留的阶段计划与历次执行记录。

## 2026-12-12 · 已闭合的暗端校准决定

截至 12 月 12 日，存储清理、原分母恢复、787 来源的配对 DCR 端点和独立物理扫描的星等项检验已完成。两项均保留 C0。全域检索的 18,110 份来源回执和既有成员归属已完成，仍需竞争轨迹的稳健重拟合、真实源级归属及同主表验收。常规新增 24 个计费节点小时已获批，包括最终交付的 5 小时；新校准重算的条件额度为 24 小时，本轮判据未触发该额度。

- 全部 787 个物理来源、339,024 条模型记录已复原并核验。首次得到按原规则独立留出的两档 QSO（5,142 / 3,367）。平均北向绝对零点变化 −0.293 mas/yr，但 22–23 等的扫描抽样上界 +0.273 超过 +0.10。
- 额外 SDSS r 星等项在 33 个独立扫描上的斜率为 −1.79 ± 0.92 mas/mag。保留质量修复的无色项 C0。本轮无全域校准重放；条件 24 节点小时继续封存。全域高自行竞争、身份、读回与签发继续。[科学结果](../reports/experiment_A_v2.8_calibration_and_motion.md)

# Current task — 2026-12-12

**2026-12-12 execution status.** Verified cleanup recovered 617.17 GiB. The current master, 18,110 signed origins, independent validation pairs, four reference components and saved DCR/HPM files remain available. The 188-parent ledger reconciles to 45.73357421875 billed CPU node-hours. A single extension of up to 48.0 hours was approved, including 24.0 conditional on independent calibration adoption. [Storage evidence and complete resource plan](../reports/v28_storage_and_resource_plan.md).

## Completed science anchor

The completed v2.7 science release is b0ea1fc5f9ba93094310e4bc66386bb797c091de on experiment-a-v2.7-unified-main. It contains 903,202,532 master rows, 518,854,970 finite PMs, complete evaluation over the registered footprint, and 12 paper figure groups. The adopted model is the quality-corrected achromatic base with the user's accepted reference-galaxy selection.

[Release receipt](../results/summary/v27_production_release_summary.json) · [Completed report](../reports/experiment_A_v2.7_integrated_production.md) · [Current method and samples](current_method_and_samples.md)

## Active integrated stage

Execute [the complete 2026-12-12 task](next_stage_20261212.md), guided by [the scientific review](../reports/review_20261212.md):

1. Reclaim verified obsolete project storage after protecting actual current and planned dependencies.
2. Trace and complete the saved DCR denominator/PM endpoint; diagnose residual colour and magnitude terms using existing data.
3. Extend motion-aware association across the eligible footprint and integrate accepted HPM sources into the single main master.
4. Make temporal-information, association, epoch-position and calibration-support metadata usable.
5. Deliver final same-master scientific summaries, selected paper-quality figures, lineage, dependency and resource records.

The latest user explicitly authorizes project cleanup and systematic HPM inclusion. These requirements supersede older blanket read-only wording for obsolete project products and the old pause on new footprint-wide HPM discovery. Preserve other projects and active dependencies.

The recorded charge is 45.73357421875/45.75 billed CPU node-hours. Complete authorized cleanup and lightweight preparation within site rules; price the complete remaining science stage in one request. Fresh scientific allocations require a recorded extension. Once authorized, continue through the complete stage.

The assistant writes the paper; Codex supplies data, figures and numerical/method evidence. [Paper preparation plan](paper_plan_20261212.md). Keep Gaia DR4, PSF/pixel remeasurement and the rejected colour–colour galaxy cut outside this stage.
