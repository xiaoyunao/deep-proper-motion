# v2.19 数据交接表 · 正式 J 对照旧稿

核对对象为 [仓库稿](../paper/manuscript.md)，科学锚点 f4aaeca，文件 SHA-256 为 `ab8b86e6afcf95c9bd448e739a46adb15c5fb728403caf9dfe0d7dde96aa8792`。项目 paper、桌面和下载目录未见可核对的 12 月 13 日 v2.11 独立稿件。以下 v2.11 段落名称指 [当日科学表](v211_science_tables.md) 与 [签发摘要](../results/summary/v211_changes.json)，待作者对应稿件段落与附录编号。正文、署名与正式图注未改。

三数顺序均为 [21,22)、[22,23)、[23,23.5)。PM 为 mas/yr，E/N 为 μα*、μδ，P68 从零算二维模，不先减中位。表中 A 为 [本次对账](../results/summary/v219_p0_audit.json)，脚本 [v219-p0.py](../scripts/v219-p0.py)。下列键前缀皆在 results/summary，脚本皆在 src/deep_pm。

|原版与位置|原值|正式 J 值|选择与单位|表键 · 生成脚本|替换图或表|
|---|---|---|---|---|---|
|仓库稿 Abstract L7，§5.1 L173，结论 L276|902,927,408 / 518,650,953 / 384,276,455|902,921,192 / 518,647,598 / 384,273,594|全表记录 / 有限 / 无解，行|A.parent,status · v219-p0.py|表 1|
|Abstract L7，Data L31|18,110 块，12,821.13 / 12,779.81|历史联合机会与多历元机会保留原口径。另列登记 15,062.59，与 SDSS 扫描交集 13,187.25|deg²，后两数用 0.025° 网格。几何、时基和源数分开|v212_summary.area.40 · closure_scope_v210.py|足迹表|
|Data L35–56|形态中性，4 分量 166,458 组，QSO 2,753,187，其中缺 r 24,312，留出星系 13,583,730|保留。主区联合 QSO 2,353,364，单一留出身份、无训练的星系 13,509,188|身份计数，无星等限制|v212_reference.components.groups，v212_pairs.n,joint，v212_gmaps.n · unified_reference_v212.py，unified_science_v212.py|表 1，图 3|
|Methods L60–113，§4 L126–167，Discussion L260–264，结论 L282|C0，旧试验 5,142 / 3,367，暗档上界 +0.273|J，用 DECam g/r/z 分支 k、点状东向 L 与两轴 M，实际施加 189,761,878 / 89,076,453 / 146,135,508|至少一次，源，允许重叠。SDSS 额外 k 仍为 0，50 mas 底噪，48 次同步扰动|v212_applied.rows · unified_fit_v212.py，unified_closure_v212.py|[系数表](v212_terms.md)，图 6|
|§4 原试验端点|早期 C0 的 787 块试验|独立身份确认 45,860 / 27,369 / 1,559，主档可评价偏差场 52,406，1.329 → 1.018，下降 23.4%|光谱参照 r，主区联合。保留原试验记录，须更换分母|v212_pairs.confirmation.registered_field · unified_science_v212.py|图 6，校准表|
|§5.1 L175–181|263,366,746 / 8,092,187 / 241,717,020 / 5,475,000|263,370,587 / 8,092,183 / 241,711,577 / 5,473,251|全域有限解，联合多 / 联合双 / NSC / SDSS|v212_summary.by_mode · unified_closure_v212.py|表 1|
|§5.1 L183|350,052,263 / 93,690,302|350,051,195 / 93,689,487|缺 r，全部 / 有限，行|A.parent_unknown_r,finite.unknown_r · v219-p0.py|表 1|
|§5.1 L185，结论 L280|254,942 修订，530,066 被替代|258,785 修订，540,125 被替代。新加 3,843，其中 3,804 合并、39 替代|物理身份，不代表速度超过阈值|v29_assessment.adopted,replaced,new · chromatic_closure_v29.py|运动表|
|§5.2 L191–197，Abstract，结论|三表共同 836,054 / 496,144 / 43,593|J 与 Xiao 配对 840,852 / 505,907 / 44,213。J 与 NSC 另有 876,488 / 523,147 / 49,138|多历元，前者主区、PM_SOURCE=DESI，后者登记区|A.paired[].ours.n · unified_science_v212.py|图 00，表 2|
|§5.2 L195–197|本表 7.06 / 10.67 / 14.30，Xiao 7.71 / 12.49 / 15.95，改善 8.5 / 14.5 / 10.3%|J 6.939 / 10.641 / 14.312，Xiao 7.718 / 12.487 / 15.948，改善 10.09 / 14.78 / 10.26%|J–Xiao，主区联合多历元，PM 与 %|A.paired[xiao].ours,external,gain_external_pct · v219-p0.py|图 00|
|§5.2 L195–197，NSC 列|36.35 / 47.24 / 82.72|J 6.930 / 10.717 / 14.501，NSC 36.397 / 47.541 / 82.762|J–NSC，登记区联合多历元，PM|A.paired[nsc].ours,external · v219-p0.py|图 00 单列|
|§5.2 L199–201|本表 NMAD 4.31/4.37，6.51/6.50，8.72/8.72。北 −0.715 / −0.613 / −0.585|J 4.305/4.269，6.533/6.463，8.708/8.747。北 −0.094 / +0.133 / +0.344，Xiao +0.324 / +0.312 / +0.445|J–Xiao，联合多历元，PM|A.paired[xiao].ours.nmad,median · unified_science_v212.py|表 2|
|§5.2 L199|尾率本表 1.86 / 7.64 / 15.95，Xiao 3.23 / 12.26 / 20.71|J 1.81 / 7.61 / 16.01，Xiao 3.23 / 12.22 / 20.71|J–Xiao 同源，多历元，模 >20，%|A.paired[xiao].ours.tail,external.tail · v219-p0.py|图 00|
|§5.2 L203|最暗全模式 21.48 对 17.32，NSC-only 73.91 对 Xiao 20.79|取消跨模式 Xiao 比较。联合双历元最暗 933 个 J 19.989，Xiao 17.121。仅 NSC 同源 67,690 个 J 66.852，NSC 68.012|23–23.5，PM。全表此档 NSC-only / 联合多为 45,225,902 / 8,210,295|v212_pairs.rows，v212_applied.rows · unified_science_v212.py|图 00，模式表|
|§5.3 L207|NSIDE 16，1,261 格，−0.018/+0.071，绝对 P90 0.843/0.702|NSIDE 64，15,274 格，−0.008/+0.066，绝对 P90 2.230/2.013|主区联合留出星系，格等权 PM；新尺度不能直接相减|A.sky.galaxy · v219-p0.py|[图 3a](../figures/v212_production/galaxies_sky.pdf)|
|§5.3 L209|22–22.5，1,040 格，−0.286/−0.512|全星等 14,116 格，−0.040/−0.184，绝对 P90 2.348/2.123|主区联合光谱 QSO，格等权 PM，星等口径变化|A.sky.qso · v219-p0.py|[图 3b](../figures/v212_production/joint_sky.pdf)|
|§5.4 L213–222|100–300 和 300–1000 各 26,254 / 42,252、28 / 1,557|最新**关联阶段** 26,280 / 42,252 与 1,235 / 1,557；原生门槛后 26,218 / 41,404 与 1,235 / 1,517|留出 DR3，速度 PM。源成员继承，矢量检验为重拟合前历史值|A.motion.recovery · v219-p0.py|运动表|
|§5.4 L224–226|地基 / 辅助上界 1.65 / 3.22%，暗端 33,624|0.827 / 0.805%；原暗端数加 368 得 33,992，23–23.5 为 1,284。原地基独占比例待核|300–1000 试验负对照，暗端为主表 21–23.5，不对速度设限|v29_assessment.routes，[v2.9 记录](experiment_A_v2.9_chromatic.md) · chromatic_closure_v29.py|运动表|
|§5.5 L230|HLC 285,824/286,418，P68 12.85，GPS1+ 33.39|HLC 285,825/286,418，主区联合 285,495，P68 12.815。GPS1+ 143,562/145,140，主区联合 138,155，32.474|外表 r=21–22，唯一位置与联合 PM 差分别计数|v212_stellar.*.all_parent,main_n,adopted · unified_science_v212.py|[HLC](../figures/v212_production/hlc.pdf)，[GPS1+](../figures/v212_production/gps1_plus.pdf)|
|§5.5 L232–242|HLC 9→97 /131，GPS1+ 13→21 /6,277，HLC 最暗 2 机会|前项为旧版速度子样本，勿直接沿用作 J；最暗 HLC 两机会，主区联合仅 1，GPS1+ 0|外表 r，最暗 23–23.5，无精度估计|v212_stellar.*.main_n · unified_science_v212.py|外表表|
|§5.6 L246|61.0/21.8/15.0%，42.3/44.6%，85.7%|61.1/21.8/15.0%，42.2/45.0%，85.8%|主区 1/128 哈希，最暗联合多 SDSS/NSC/底噪，联合双 SDSS/NSC，NSC-only 的 NSC。东向分项中位|v212_variance.rows · unified_closure_v212.py|[方差图](../figures/v212_production/motion_variance_by_mode.pdf)|
|Discussion L254–258|24,378,148 不足一天，5,674,424 外推|24,377,823 不足一天，5,659,055 处于登记区外|全表有限解，各自计数，允许重叠|A.subday,outside_registered · v219-p0.py|表 1|
|v2.11 Data、Results、计数附录|主区联合 270,734,238，多 262,680,012，双 8,054,226|270,734,256，多 262,680,024，双 8,054,232|模式和成员未变。J2015.5 几何净变化 +18 / +12 / +6|A.previous_main,main_modes · v219-p0.py|表 1|
|v2.11 Results、精度附录|C0 对 Xiao 多历元 840,851 / 505,907 / 44,213，P68 7.075 / 10.719 / 14.324，改善 8.33 / 14.16 / 10.18%|J 见上。C0 在 J 选中的逐行同源分母上重估，首档 +1，P68 保留三位不变|主区联合多历元，PM 与 %。配对分母取 J 位置|v211_changes.xiao_pairs，A.paired[xiao].before · unified_science_v212.py|图 00|
|v2.11 Methods、Discussion、附录|C0，附加 DCR=0|正式 J 仅核心带；SDSS 附加 k=0，T 仅供局部检验|生产标定与局部试验分开|v212_release.adopted，v212_lock.model · unified_model_v212.py|[表 3](v212_terms.md)|

**更换图件时的限制。** 图 00 及脚本在[选样说明](v219_selection.md)。图 3 两图均取每格至少 30 个对象、5 个主导组、两轴中位误差代理至多 2 mas/yr。旧稿的 NSIDE 16 覆盖率没有从新图反演。正文若要保留原尺度或三表严格交集，须另作同尺度、同分母读出。图号均为事实交接索引，由作者确定最终编排。

### 附录与底表核查补充

抽查 226,500 行（六个普通来源块及运动桶 5,000 行），[实际漏斗与跨区身份核查](v219_selection.md#实测选择漏斗)的普通流程由 91,280 个主区联合解留 19,525 个示例子样本。此数仅用于选样演示，不能替换全域恒星数。已签发主表的 J 坐标有 134 个抽查有限解位于旧 owner 矩形之外，图表选区遵循 J 的几何编码。锁定确认 QSO 东 / 北单轴 1σ 覆盖按光谱 r 为 76.63% / 76.70%、74.28% / 74.65%、71.46% / 71.39%。原稿无相同分母可替代值，见 A.confirmation.locked_spectroscopic_r，计算源为 unified_validate_v212.compare 与 unified_science_v212.frozen_recheck。M3、M5 的光度超额和 COSMOS 的 J 几何机会只作支持说明，不进外部绝对精度表。
