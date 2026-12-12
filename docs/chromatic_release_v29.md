# v2.9 主表访问与复核 · 2026-12-13

本版只有一个采用入口。[签发记录](../results/summary/v29_release.json)对应 902,921,192 行，518,647,598 个有限四参数解。使用 [C0](current_method_and_samples.md)、已核实的坏测量处理、旧参考成员与 48 个同步实现。星等、颜色、残余 DCR 和附加空间项全部未采用。[成对决策](../results/summary/v29_decision.json)与[数值变更](../results/summary/v29_science_changes.json)分别记录模型检验和身份变更。

## 只读入口

在 NERSC 已分配的 CPU 节点，用项目运行环境和本分支 src 路径执行。以下仅检索小组已修订键。主表有外部 Parquet 依赖，勿在登录节点做表查询。

```python
from pathlib import Path
import os
from deep_pm.chromatic_stage_v29 import open_master

base = Path(os.environ["PSCRATCH"]) / "deep-proper-motion"
with open_master(base) as db:
    db.execute("SET threads=4")
    rows = db.sql("""
        SELECT physical_id, r, status, pmra, pmdec, cov4, mode,
               span_years, maximum_group_leverage, adopted_position_model,
               trial_colour_support, trial_supported_visits, trial_total_visits
        FROM master WHERE key_id BETWEEN -12 AND -1
    """).fetchall()
    assert len(rows) == 12
```

- 按版本和 `physical_id` 识别物理源。内部 `key_id` 负号表示修订，不能作为永久跨版标识。用 `motion_aliases(previous_id, adopted_id)` 将旧身份映射到采用身份，多个旧键可指向一条新记录。修订成员查 `motion_member_origins(physical_id, id, origin)`。取实际测量时按采用的成员和来源调用 [observed_epochs(base, members, origins)](../src/deep_pm/observed_epochs_v28.py)，历元位置与传播的 J2015.5 状态分开。
- ICRS 的 pmra 是含 cos δ 的东向分量，pmdec 是北向分量，单位 mas/yr。cov4 按东位置、东向自行、北位置、北向自行的顺序，行优先展开，位置单位 mas。DuckDB 的一基下标 6 和 16 是自行方差，8 与 14 是对应交叉项。组平移通过相同编号的参考扰动传播，跨源平均时不能把公共项按独立源数缩小。
- 主样本保留已知观测 r<23.5 或未知 r。形态、邻近、历元、参考角色和误差用于分层。没有运动解时保留状态。对科学样本另检查 mode、时基、杠杆、有限协方差及参考历元外推。特别注意 24,377,823 个不足一天的形式解。
- `adopted_position_model` 全表为 C0。`trial_colour_support` 仅描述未换成员的试验对象，取值为 not_tested、missing_colour、outside_domain、partial、supported。两个计数为输入颜色和几何适用的测量数与总数。未测对象的计数为空。它们不能证明颜色修正已应用或该源满足精度标准。

## 依赖和运行顺序

签发根为项目下的 `v2.9/release.json`，查询时检查决策、试验支持表、父清单和修订库。保留 `v2.9/private_trial_support.parquet`、`v2.9/adopted/v2.8/adoption/` 内的签发记录和 amendments.duckdb、v2.7/main-production 下的 closure/master.duckdb 和它引用的外部来源表。保留 v2.4 运行环境和登记、v2.6 原生输入及其校验、生产参考与同步抽样、v2.8 证据和验证配对、v2.9 的访问设计、拟合、留出与控制。只复制 duckdb 文件不能重建主表。

以下是已执行的依赖次序，供核查和隔离复现。原签发树不可覆盖。完整的生产处理须按 [协议](chromatic_protocol_v29.md) 保持身份划分及训练、决策、终验隔离。用 [Slurm 工作脚本](../scripts/v27-worker.sh) 传入 checkout、下列模块和参数。每个模块名省略 deep_pm. 前缀，worker 自动补齐。旧清理作业不属于复现流程。

1. chromatic_inventory_v29 后，chromatic_visits_v29 的参数是并发数和限制数，限制数 0 表示全部登记试验区域。核对 registry、reference、release 和 private_visit_design 的签名。chromatic_galaxies_v29 与 chromatic_stars_v29 分别读留出和 DR3。
2. chromatic_pilot_v29 44 train 输出训练、开发和留组比较。先锁定 selection，再由 chromatic_stage_v29 final 读取或产生 paired、pm_endpoint、decision 及控制功效。以 ba3ed50 的终验规则为准。chromatic_transfer_v29、chromatic_figures_v29 和 chromatic_conditions_v29 用于独立转移、条件诊断和敏感性读出，不能回写采用条件。
3. 仅本次 C0 路线，chromatic_motion_v29 scan i 4 48 对 i=0,1,2,3 分区。四份成功后运行 chromatic_motion_v29 assess 40、chromatic_closure_v29。核对旧修订、成员原生键和别名。chromatic_opportunity_v29 读留出机会，chromatic_stage_v29 的 readback、recovery 分别产生同表统计与检验，完成后执行 deliver。签发实现见 df329be。签名不一致应查明上游版本，不能直接跳过。
4. 费用以父作业实际 AllocTRES.billing 和秒数计，见[终账](../results/summary/v29_resource_final.json)。[存储记录](../results/summary/v29_storage.json)仅涉及有独立证据副本的 CSV。

## 本地复核

已有公开汇总和预计算图时，只需在仓库根运行最后两行即可重绘本地图、核验图和输入 SHA、重建变更表。前两步用于有权限时更新白名单汇总，host 和 base 分别是已有 SSH 目标与远端项目根。

```bash
for part in inventory training final panels conditions release; do
    python3 scripts/v29-collect.py "$host" "$base" "$part" || break
done
PYTHONPATH=src python3 scripts/v29-account.py . "$host" "$base" --terminal
PYTHONPATH=src python3 -m deep_pm.chromatic_atlas_v29 .
PYTHONPATH=src python3 scripts/v29-facts.py .
```

公共汇总能复查数字和图件。逐源成员、历元、控制提案及外部匹配只保存在 PScratch。重绘 PDF 的软件版本和时间元数据可能改变文件摘要，引用时使用同一版 [图件清单](../figures/v29_production/figure_sources.json) 与变更表。
