# v2.11　唯一签发入口与复算

[任务](final_chromatic_v211.md) · [预登记](protocol_v211.md) · [结论](../reports/experiment_A_v2.11_final_chromatic.md) · [签发清单](../results/summary/v211_release.json) · [历史输入定义](closure_method_v210.md)

## NERSC CPU 分配内查询

在项目 Python 环境内、仓库根目录运行。外部 Parquet 和 DuckDB 仅在项目 PScratch 有效。GitHub 提供程序与公开聚合。

```bash
PYTHONPATH=src python3 - <<'PY'
from pathlib import Path
import os
from deep_pm.final_release_v211 import open_master
assert os.environ['SLURM_JOB_ID']
with open_master(Path(os.environ['PSCRATCH'])/'deep-proper-motion') as db:
    db.execute("SET threads=32")
    db.execute("SET memory_limit='180GB'")
    print(db.sql("""
       SELECT physical_id, status, mode, r, pmra, pmdec, cov4, adopted_position_model,
              catalogue_version, extra_dcr_applied, confirmation_colour_support
       FROM master WHERE key_id BETWEEN -12 AND -1
    """).fetchall())
PY
```

主精度谓词为 `main_sky AND fitted_sdss AND fitted_nsc AND mode='joint_multi_epoch'`，双历元另用 `joint_two_epoch`。主表取数不加此限制。物理源身份、状态原因、成员、参考版本、J2015.5 的标准东北向位置/自行与完整条件 4×4 协方差沿用[父表](chromatic_release_v29.md)。缺 r 仍有行。已采用 C0，extra_dcr_applied 为 false。confirmation_colour_support、confirmation_visits 和 confirmation_total 描述试验入选源的代理可用性，不等于直接项非零。v210_* 列保留前次诊断。所有确认附件先按 physical_id 唯一聚合后左连。

查询检查 v2.11/release.json 指向的选择、配对、决策、模型、响应和 private_applicability.parquet，以及 v2.10 和 v2.9 原始链。签发时重算 33 个窄分片 SHA 并审计成员；每次交互查询不扫描所有文件。保留 v2.7 原始 master.duckdb 外部 origin、science-readback 与同步参考、v2.9/adopted 的运动修订库、v2.10 的几何分片、回执及全部签名依赖。v2.11 的 private_result 和 private_positions 均是诊断缓存，不作目录入口。

## 模型与误差

保留 SDSS 每物理 run 的 r 坐标与对应时刻。沿用 [SDSS 上游校正](https://www.sdss4.org/dr17/algorithms/astrometry/)，不再向 APO 施加 DCR。试验用观测 SDSS PSF 颜色，APO 的 r−i 枢轴 0.3，NSC 的 g−i 枢轴 0.7。r−i 在 [−1,2.5]、g−i 在 [−1,4]、sec z 在 [1,5]、有源 r 和有效两色误差，且 σ(g−i)≤0.5 mag 才允许直接项。无 QSO 专属颜色先验。缺颜色或范围外只传播参考变化，母表不因此减行。DR3 仅用于亮端转移，[NSC 标定](https://arxiv.org/abs/2011.08868)与 Gaia 共享框架。

天顶按 TT 观测历元、地球自转和台址求出，投到源局部东、北，以视线分量归一得到 tan z 乘天顶单位向量。核心取 k(c−c₀)tan z，联合候选另有二维 L(c−c₀)、M(r−21) 和 V(m−同带中位数)。后者只用 10–35 等、误差 0–1 的测量，偏离截至 ±1 mag。APO 的 L、M 为相对规范零，单次 V 可估。用冻结训练行消去源与物理组常量，按观测单位估不确定度。系数收缩为 τ²/(τ²+Vjj)，核心 g/r/z 的 τ=40/20/6，其他项为 5 mas/mag。星系采用已有独立同带几何响应。每次改变项集时在同一组顺序重构 Schur 响应，NSC 组中位归零。按顺序累积的参考贡献与全部固定权响应核至 10⁻⁶ mas。点源位置减去投影后的直接项及组平移变化，按两轴原生误差和每轴 50 mas 底噪的完整前向协方差，稳健重拟合，转换 ICRS。

48 个同步实现中按相同编号叠加原参考、星系系数引起的组响应、点源系数、源共享颜色协方差及适用亮度项，计算新的自行误差和参考交叉项。联合静态项仅在开发中竞争，最终留出只为核心做误差传播。未逐星重新抽参考星系光度。原稳健参考权的线性响应仅用于试验。旧小分量完整重解的差异见[历史结果](../reports/experiment_A_v2.10_chromatic_closure.md)，不能当作本次完整重解。

## 配对与推断口径

- 新对象先排除旧来源块和旧个体，再依签名成员和最终归属检验。确认样本按光谱参考 r；终验两档按 sky cell × 星等 × g−i 是否达到 0.7 分层，每层至少 20 个有支持对象。偏差场为各层东、北中位平方和的等层均值开方。PM 保护项保留无支持对象。带权分位按累计权重首次达到阈值；公开 endpoint 的 by_mag 为普通分位，报告采用 strata_details 的经验逆分位。两者在偶数样本上可不同。
- 正交诊断复用同组中心化、每源等权、位置裁至 ±600 mas 的回归，控制颜色、亮度、视宁度、单次亮度偏差、点状标志、交互及红移。每带斜率等权 RMS，夜聚类的一阶扰动 499 次。主判据用其他夜随校正更新的源位置，固定其他夜只追因。留出一夜的多条记录可能共享比较中心。
- 光谱身份沿用已去重 DR16Q、DESI 及 Matterhorn 增量，0.5″ 认领后保留唯一有效主表身份，排除已参与校准或多重参考者。Xiao 和 NSC 分别沿用已签名独立位置查找。两条 Xiao 读取路径均限定 PM_SOURCE=DESI。主表观测 r 给同一对两边分箱。NSC 对照按登记全域分模式；极短时基外表的大误差保留。
- [GPS1+ I/351](https://cdsarc.cds.unistra.fr/viz-bin/cat/I/351) 的 pmxRA 已含 cos δ。使用保留的 J2010 PS1 坐标与从 J2015.5 传播的本表位置，原匹配不因 PM 差值而变更。按 [Tian 等的表注](https://iopscience.iop.org/article/10.3847/1538-4365/ab8d27/pdf#page=4)，Flag 由 PS1=0、2MASS=5、SDSS=10、Gaia=20 组合，保留逐值统计。验证两个方向及差值对测量均值，重算 ours−external 的符号并核验唯一 ground_id 与修订身份。双边误差模型按整数外部星等和输入分组；以本表中位为中心、0.5/2/5/10/20/45/120/500 mas/yr 为尺度的混合高斯，按 x 方误差 EM 32 步求混合比例。逐源采用异方差，协方差设 ρσxσy。条件 y|x 似然估自由截距和斜率，另固定 b=1 模拟。ρ 非测量值，各层拟合见 [JSON](../results/summary/v211_external.json.gz)。没有把正向和反向斜率互作倒数。

## 复算顺序

真实计算仅用 NERSC Slurm，保留各作业运行快照。入口为 `scripts/v27-worker.sh <snapshot> <module>`。按 final_sample_v211、final_model_v211、final_external_v211、final_trial_v211 顺序，之后 final_panels_v211 与 final_pairs_v211，最后 final_release_v211、final_budget_v211、final_support_v211、final_overlap_v211。最后一个使用原临时副本时可生成清理证据；副本已清理，保留 staging.json。不要向已签发目录重复提交。历史研究预算与未动用的生产额度分开记账。

可在本地从已提交汇总复核、重制图表。PDF 渲染的时间戳和字体可能改变文件摘要。

```bash
PYTHONPATH=src python3 scripts/v211-facts.py
PYTHONPATH=src python3 -m deep_pm.final_figures_v211
```
