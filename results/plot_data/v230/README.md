# v2.30 数值底表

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
