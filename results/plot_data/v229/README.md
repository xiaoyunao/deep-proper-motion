# Proper Motion v2.29 · 科学数值交接

这是表格与定义包。签发基准为 v2.27 T，历史对照锁定 [8dcc5ee](https://github.com/xiaoyunao/deep-proper-motion/tree/8dcc5ee352a476fb60d4f8458c313d7ee937b113/results/summary/v228)。无新增图件。入口为 [总报告](../../../reports/v229_summary.md)、[复验方法](../../../docs/reproduction_v229.md) 和 [manifest](manifest.json)。从同一个提交取本目录及 scripts/v229 下的数值核验程序，在仓库根目录运行。

```bash
python3 -B scripts/v229/verify_public.py results/plot_data/v229
```

## 统计含义

ICRS，J2015.5。E=μα*，含 cos δ，N=μδ，mas/yr。测量残差为本方法减外参，QSO 真值为 0。位置残差单位 mas。方差单位为相应平方。J 是历史量，T 是签发的双端位置解，W0、repeat、星系网、零附加平移。X 为 Xiao 2025 的 DESI 地基量，Gaia 替换行不混入三路同人。A 为签发母表，B 为七个沿用质量条件共同通过者。分子、分母按物理对象或场定义，检测对和天空格不充当独立星。

除各字典标明外，按 r 左闭右开，不另做消光修正。01 用外部光谱 reference_r，02–04 用项目观测 r，05 用冻结光度母样本的消光改正 r₀。空值表示未定义、缺资料或未过支持门槛。未列出的稀疏单元不补零。P68/P95 默认为相对原点的模长分位数，central 指去两轴中位。NMAD 是 1.4826 倍绝对中位差。QSO 超尾为模长严格大于 20。场均预测区间、单源散布、块重抽估计区间和实际覆盖率单列。新比较通常在 RING8 大区配对重抽 2,000 次，种子 229，两主档两轴同时界取分位 0.00625 和 0.99375，例外见每组字典和报告。

## 表名及主数值回查

|组|入口与取数|支持的分析|
|---|---|---|
|00|[family](00_family.csv)、[resources](00_resources.json)|盘点、字节及计费。仅供审计，不作科学图|
|01|[逐表字段](01_attrition_fields.json)，trial_rates 取 role=all、band=22 的 opp、Xgood、Tgood，held 读 new_label_good、neg。flow 按 onlyX 的 first_reason 加总。trial_intervals 与 trial_motion 对照|外部母集四格、关口、天空、去向与唯一补接。trace 与 native 及 components 为分层深查，不能叠加为全域总数|
|02|[定义](02_zero_selection_fields.json)，moments、intervals、delete、trends、density、stars 及 independent。按角色、档、arm 与方法取 4603 和 14273 两行|亮暗、颜色、星性与红移的残差分布、二维计数和单撤；两层历史已读，不能再当新独立样本|
|03|[定义](03_geometry_sky_fields.json)，roles、pairs、direction、endpoints、joint、observations 以及 grid、covariance、contrast|位置改正、天顶投影与物理负控、早晚端和跨星等天区共变。天图按格号连同面积和父格配对|
|04|[定义](04_clusters_fields.json)，counts、flow、gates 与 motion 按团和层配对。comparison 的 samples 和 paired 给群体结果。CMD、profile、sector 分列|固定 15 团的数量、净超额、成员变化和有符号旁场加权运动；未过者只作失效诊断|
|05|[定义](05_ngc5466_fields.json)，models、support、geometry、leave|NGC 5466 亮暗和删组，直接差及协方差。亮、暗和差值不得当三个独立量|
|06|[定义](06_definitions.json)，curves 同场固定 N 与孔径，halves、single、repeat、training、field_errors、scores、support|221 场的观测值与交叉预测、覆盖和误差椭圆。训练折预测不得作为独立星扣除|

00 的 family 为产品族，items 含目录及链接，files 为文件数，linked 为多链接文件名数，logical_path 按路径，logical 和 allocated 在四版本范围内按 inode 去重，单位字节。00 的 Mac before/after 是可用字节和 inode，远端配额记录已用量。时间为带时区的采样点。失败作业计费一次。

## 分辨率和复算边界

CSV 或 gzip CSV 首行为字段，JSON 给箱边、矩阵顺序、控制层和空项。使用原始浮点列，不能用报告的四舍五入值反算。1 维边际与多个交叉层会复用身份，不能跨字段相加。极少数为 1 的计数仅是粗域边际，不携带对象位置、访次或逐源运动。统计表不含可链接到光谱行的键。公开包支持复算已登记曲线、同格对比、场级评分及团均量；新的对象切分、原始成员复归、未公开细格和逐曝光重抽仍需授权环境。不得将零交集解释为恒星零风险。

旧七表按 manifest 的 legacy_sha256 逐件锁定。空间有效面积来自同提交的 results/summary/v228/area/area32.csv.gz。重复性继承相同提交的 results/summary/v227_audit.json 和 figures/v228/05a_repeat.csv，数值已列于 06_repeat.csv。全部为聚合数据，本轮不需要取旧图。
