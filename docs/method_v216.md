# v2.16 | 从物理组偏移到群体平均自行

本轮只读 v2.12 J。主表、成员、发布误差、历史参考和 v2.15 L 均原位保留。无拍摄、测光、匹配或全天更新。预设见 [protocol_v216](protocol_v216.md)。

## 输入与冻结

- [观测设计](../src/deep_pm/stellar_design_v216.py) 使用本地已归档的 v2.4 几何登记、v2.6 星系回访、v2.7 来源成员、v2.11 HLC/GPS1+、v2.12 物理归属与状态差分、缓存 Gaia DR3 和既有光谱身份。来源、差分及所有者分片经原校验和核实。参考星系来自 J 采用的 active 成员，沿用坏测量修订。留出星系按历史散列固定抽五分之一。训练、验证和锚星按 Gaia 物理身份分割。
- 普通目标在旧目录的有限解及固定测量集上评价。允许同一上游 WCS、生产分量和曝光重复出现。新样本去掉 v2.13–15 已见的物理身份及 Gaia 身份，v2.9–12 参与旧试验的 QSO 另排除。星团及旁场单列，不作为新天区。研究区样本数不是主表新增的可测星数。
- 元数据预排序复核发现，粗选使用整数 MJD，与历史带台址前缀的观测夜字符串格式不同，故晚夜去重优先级未实际生效。该步骤只改变预排序，保留全部已登记区。正式独立性检验直接读各历元按台址、UTC 和经度定义的同格式夜 ID、曝光、物理 run 与 run×camcol，要求整条轨迹满足条件。终验不据结果补挑。早端与晚端标签均相对于 v2.13–15，不能消除更早的共同基础标定。
- 历史数据复用时按实际路径验证 SHA-256。程序与协议签名记录在各阶段汇总，文件名中 dev 指 v2.15 已披露来源，new 指新取样，后缀 3 指三网络共同支持。索引 [样本与指标](metrics_v216.md)、[边界](edges_v216.md)、[空间](spatial_v216.md)、[误差](variance_v216.md)、[星团](cluster_v216.md)。

## 参考与数据流

1. [图解算](../src/deep_pm/stellar_solve_v216.py) 从 J 的生产星系光度、原组件大切平面及天顶方向重建逐观测项。对每分量抽核与生产位置改变量之差。星系至少连两个物理组，每组至少五个不同参考，迭代剥离。连通分量各有唯一平移，NSC 偏移相对 J 的分量中位为零。v2.15 L 直接复用。以 L 为唯一局部候选，保留生产 J 锚定的大尺度坐标。
2. 在上述约束上进一步要求每组五颗实际锚星，重新剥离并分解。G、A、H 均只在这个共同支撑上求解，G 与 L 是相同响应但不同观测图。H 和 A 利用传播后的 DR3 锚星位置，每源五维高斯扰动在各历元共享。H 无额外类间偏移。三者各自从单位稳健权出发，六次更新后再解一次。G 用星系平移规范，A、H 均由锚星提供绝对位置。星系的自由位置和锚星的五维扰动按 Schur 补消去。每次明确求解的是完整相连的抽样图，不能外推未选区域。
3. [固定成员拟合](../src/deep_pm/stellar_early_v216.py) 用校准后坐标独立稳健拟合，J2015.5，转换到源位置处的 ICRS 东、北。J 的终权影响矩阵乘每次位置变化，按早、晚端分别求和。再逐源重拟合只换早、只换晚和两端同时换三种位置。分端受平移规范影响，额外检查统一加 (10,−10) mas。天测误差含 50 mas 原生底噪，先过前向 Jacobian 再拟合；光度误差在同一目标不同历元间相关，48 份系数及参考扰动沿用同一索引。Gaia 验证真值仅通过地基终权对应的另一次拟合取得，绝不作目标先验。
4. [观测条件](../src/deep_pm/stellar_diagnosis_v216.py) 对静止目标在原切平面内各自减源中位坐标后转到局部东、北，Gaia 星则直接减去传播后的真值。在同组≥25 个验证测量、位置主轴标准差≥0.1° 时，统计主轴两端四分位的中位位置差/间隔。主轴是实际覆盖的长轴代理，不能直接视作望远镜精确扫描方向。此诊断无法区分真实空间梯度与同组目标混合。
5. [只读汇总](../src/deep_pm/stellar_readout_v216.py) 只读签名轨迹。以来源块、最早扫描和最终夜为三种敏感性分组；每源可能共享多个实际观测，三种区间不能相互独立相乘。新旧区域重用相同颜色模型和生产先验。局部模型未更改任何发布值。

## 私有运行与公开复现

在个人 PScratch 下创建独立 v2.16 工作树，将本仓库的 src、v216 运行脚本及协议置于只读的版本快照。工作目录须含 docs/protocol_v216.md。选择已有 Slurm 账户环境变量 DPM_ACCOUNT。通过 scripts/v216-submit.py 按实时账和实际资源申请，不在登录节点运行分析。每条计算入口仅在分配内运行。按依赖顺序使用下列模块，已存在的相符回执可跳过。development 与独立验证之间需先核实预设和数据签名。部署与提交脚本按本项目的既有私有环境编写。

~~~text
python -um deep_pm.stellar_storage_v216
python -um deep_pm.stellar_design_v216
python -um deep_pm.stellar_edges_v216
python -um deep_pm.stellar_finish_v216 dev
python -um deep_pm.stellar_finish_v216 new
~~~

finish 串联 solve、early、readout、diagnosis 和选定 J 来源/归属/状态查询。旧版纯星系分片可复用时逐个验证输入、版本及结果指纹。原始身份、计费父作业 ID、清单、机器路径均不导出。公开侧仅从允许列表同步汇总，按 reports/v216_science_tables.md 和图注所述重画。

## 缓存复核与再现

整组隔离检验在主样本读出后运行，作为额外稳健性证据，不参与模型选择。运行 `python -um deep_pm.stellar_final_v216`，读取开发及新区的已签名访问、参考和目标。十折按首个 SDSS 物理 run 或最终 NSC 夜的稳定散列分配，在该侧收集折内验证星的**全部**组，从训练集中去掉与其中任一组相交的整条轨迹。仅重估留夜底噪，保持两套点值及公共参考。每颗验证星只评分一次，不能把十折当十片独立天空。

[transfer](../results/summary/v216_transfer.json) 中，new_AG 和 dev_AG 的位置差由共同参考组的 G−A 偏移逆投影到本地两轴，再在每源早、晚访问中分别取中位。没有除以统一基线。position 是开发区物理组内沿最长轴的绝对秩位置，0 为中间四分之一，3 为两端共四分之一。首个早端组从中心到边缘的自行改变量 P68 为 2.03、2.07、2.07、2.20，末曝光为 2.11、2.10、2.04、2.09 mas/yr。使用真实检测分布作代理，不代表绝对 CCD 坐标。

[早晚读出](../results/summary/v216_early_dev.json)的全体、类别和主档中，early、late 存放按扫描与夜重采样结果。**分端位移**请读取 [arms](../results/summary/v216_arms.json) 的独立字段。按条件划分的简表用 early、late 表示位移。两处语义和单位不同。

公开环境在仓库根目录运行下列命令；图形后端或字体版本会影响 PDF 文件字节，先核对提交时的散列，再按需重画。私有签名回执与公开核验使用不同文件集合。

~~~bash
shasum -a 256 -c reports/v216_artifacts.sha256
export PYTHONPATH=src
python3 -m pytest -q tests/test_*v21[3456]*.py
python3 scripts/v216-verify.py
python3 scripts/v216-tables.py
python3 -m deep_pm.stellar_mechanismplots_v216
python3 -m deep_pm.stellar_edges_v216 plot results/summary/v216_edges.json figures/v216
python3 -m deep_pm.stellar_spaceplots_v216 --stage new
python3 -m deep_pm.stellar_varplots_v216
python3 -m deep_pm.stellar_metricsplots_v216 --stage new3
python3 -m deep_pm.stellar_clusterplots_v216
~~~
