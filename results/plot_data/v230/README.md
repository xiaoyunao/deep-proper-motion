# v2.30 数值底表

[总报告](../../../reports/v230_summary.md) · [字段及掩膜索引](definitions.json)

本轮只交接可公开聚合值。正式 T 取 v2.27 签发的完整双端位置、W0、repeat、星系网，附加平移为零。研究基线 da1519f080340b0168bf461ea493b9e39edebf58。原表、脚本、版本与哈希见 [manifest](manifest.json)，开工设计和任务书指纹见 [design](design_v230.json)。[复算入口](../../../docs/reproduction_v230.md)。

## P0 · 同一空间网格上的三份样本

[字段字典](sky/definitions.json)和各表旁的 JSON 给出实际分母、来源、单位及缺失含义。所有表按 UTF-8，band 按字符串读入。没有逐源数据或新图。

| 科学问题 | 输入文件 | 选择 |
|---|---|---|
| X 与 T 在同一批光谱 QSO 的零点和弥散 | [配对](sky/pair/paired_sky32_pm.csv.gz) | 按 band、cell 配对 method，主量 median、std，稳健与共同截尾分别看 nmad、joint_std |
| T 全部光谱 QSO | [QSO](sky/qso/sky32_pm.csv.gz) | 含历史验证对象，不能与配对表跨分母相减 |
| 独立留出星系 | [galaxy](sky/galaxy/sky32_pm.csv.gz) | strict_held，旧参考训练等角色剔除 |
| 哪些格变好 | [gain](sky/paired_gain32.csv.gz) | G2、Gm、Gsigma 及 pct，正值为改善 |
| 支持与面积 | [grid](sky/grid.csv.gz) | 用 cell 左连接，空白含无数据与小于 10 人 |
| 南北差异、阈值和块区间 | [regional](sky/regional.csv.gz) | zone、band、min_n、metric、weight，all3 的 fraction 为三项同好率 |
| 同人 E–N 联合密度 | [density](sky/density.json) | 由真实成对行统计，固定箱边，非独立边缘乘积 |
| 私有读回核验 | [spot](sky/spot.json) | 241 个样本×星等×格子组合，按独立布尔掩膜复算，含最低数与极端格 |

## P1 · 外部母集、明暗与缺测

- [口径和列](yield/definitions.json) · [母集](yield/parent.csv.gz) · [各区](yield/region.csv.gz) · [逐格四象限](yield/tile.csv.gz) · [赤纬带](yield/rows.csv.gz) · [四分之一星等](yield/qmag.csv.gz) · [光谱来源](yield/provenance.csv.gz)。先用外部位置与外部 r 选定机会，禁止按 T 是否成功改变分母。
- [互斥阶段](yield/stage.csv.gz) · [历史模式](yield/identity.csv.gz) · [配平前与目标权重](yield/balance.csv.gz) · [各区计数与率](yield/denominator.csv.gz) · [明暗双差](yield/contrast.csv.gz) · [分区敏感性](yield/views.csv.gz)。run、night、span、support 反映可回接历史，不能当成全体实际足迹。
- [X 回接](yield/x_sample.csv)及 [X 四象限](yield/x_side.csv) 单列 Gaia 候选和地基行。[SQL 实读](yield/direct.json)与 [输入哈希](yield/inputs.json)用于核对身分与数值。
- [原始访次字典](trace/definition.json) · [191 条早端去向](trace/epoch_loss.csv) · [独立检查](trace/independent_check.json) · [时刻正控](trace/epoch_control.csv) · [检测与上下界](trace/rates.csv) · [阶段](trace/stage.csv) · [有实际机会但无候选](trace/no_history.csv) · [加权双差](trace/difference.csv)。这些是另一个有抽样误差的估计，勿与全量路径贡献相加。

## P2 · 群体平均与带符号权重

- [星团字段](clusters/definitions.json) · [历史来源和资格](clusters/v229_history.json) · [旁场有效性](clusters/blank.csv) · [资格](clusters/gates.csv) · [外参和净值](clusters/motion.csv) · [替换差及协方差](clusters/paired.csv) · [径向和颜色星等箱](clusters/bins.json)。未通过者不从分母中抹掉。
- [NGC 5466 明暗](clusters/ngc_contrast.csv) · [共同组](clusters/ngc_visits.csv) · [双差](clusters/ngc_double.csv) · [同人删组与删成员](clusters/ngc_leave.csv) · [位置差](clusters/ngc_position.csv)。专用光度名单与旧 15 团口径各自独立。
- [场均字典](fields/definitions.json) · [伪团](fields/signed.csv.gz) · [分块](fields/blocks.csv) · [评分](fields/scores.csv) · [覆盖曲线](fields/coverage.csv) · [支持差距](fields/resolution.csv)。预测分数下降为改善，结合面积代价和可迁移范围判断。

## 机时、清理与隐私

[jobs](jobs.csv) 记录真实父单、最大费用、实际计费、物理核时、签收的源文件清单摘要和步骤计数器。MaxDiskRead/Write 和 RSS 的 0 可能是短任务未采样，不能据此推断没有读写。[account](account.json) 区分实际项目内账和站点两池，两端快照受不相关作业影响。[runtime](runtime.json) 记录计算环境、输入文件字节及冷读。read_sizes 顺序为 v2.29 base、classified、v2.28 qso、v2.23 quality、机会格。signed_bytes 为 2266 个签发分区总字节。[远端三验](reclaim.json) 记录被删除重复投影的摘要，真实路径保留在私有日志。已发布文件为统计及数值程序，角色、原始观测、逐源记录和可反查身份不公开。无新增图或绘图程序。
