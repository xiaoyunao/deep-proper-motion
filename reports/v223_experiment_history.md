# v2.23 历史判据与实测证据

**当前唯一全域解是 v2.12 签发的 J，保留原 W 和 E0。** 下表逐项索引已有结果，没有重做模型选型。v2.23 的验收测量独立列在[本轮科学表](v223_science_tables.md)。一次历史发现、对原数字的复算和正式样本的检验分开记。

[机读台账](../results/summary/v223_history.json) · [版本、脚本、图及原始汇总的修订链](../results/summary/v223_history_sources.json) · [离线证据包](../results/summary/v223_history_pack.json) · [重建程序](../scripts/v223-history.py)

## 可检索范围与缺口

截止研究主线 8bb48aa 与独立 g 支线 9a7d7db。检查 1,045 个不同提交，含早期分支、标签 freeze-v1.2-13d4e29 与 intake 支线。后两者在主线祖先中。g 支线单独列出，不能再当成全域实验。两棵树按路径取并集，同路径的不同版本可按提交取回。

|核查单位|找到|已收录|说明|
|---|---:|---:|---|
|实验报告|46|46|含跨批续报及独立支线|
|报告及 v2.12 科学表内带数量或失败说明的段落组|429|429|按标题和行区间索引，含方法、预算及限制，不能按组数声称独立实验数|
|可直接核对两端值的重点检验|121|121|2 对明确重读已指向原行，扣除后 119 行；各行仍可能共用对象|
|公开汇总文件|1,148|1,148|按解压后 SHA-256 归并 1 份，余 1,147 个内容|
|同路径汇总的后续版本|38|38|记录增改删和 Git 对象，修订不必然意味着原数据错误|
|明确失效的数值或解释组|9|9|以下列为人工逐项核对下限，不能把所有失败运行均列为科学撤回|
|安全否决或没有执行的重点路径|6|6|不计为独立试验|

可直接检索的证据粒度包括整篇报告、节、表行、脱敏汇总及其历史版本。实验 ID 取报告版本加批次后缀，检验号对应确定的一对估计量。同一批的重试按路径、提交及哈希回接。检验号和原始文件数量均不能等同于独立天区或重抽自由度。各版的仪器、输入、配置、适用掩码、用过的验证角色和未采纳条件详见对应固定版本方法与报告。完整脚本和已公开数组按内容地址引用，不额外复制历史大表。

重点检验的原始行定位失败 0 条，行内未单列区间 86 条，涉及阶段缺单独资源回执 23 份。区间字段留空只代表未在此行摘录，不证明原试验没有区间。WORKLOG 的 255 个故障或恢复关键词行另外保留原位置，包含正常的重试。仅给报告数字的检验可复算差值及舍入值，不能据此重造原始不确定度。旧私有数据是否可再生须另查 P4 三验；没有从 Git 推定私人文件可删。未进入上述记录的私有试跑、失效对话链接和未跟踪的历史缓存没有可证明的总数。不将来源不明的私人材料当作可独立复算。

## 使用这些证据的范围

|问法|可据以重读的记录|易误读处|
|---|---|---|
|长时基和重复观测能否改善同一颗星的误差|02-b → 03-a 是 Pal 5 同批亮星。12-a/b 与 13-a/b 是连续 C 区普通及重复扫描的重复读出|不能把代表性不同的天区相减推断增加一次扫描的因果效应|
|增加测量与新增源有什么区别|14-a/b、15-a/b、16-a/b 的光谱位置控制，17w/c/f 的目录产出，18-a 的盲目录|同夜测量不能视为新的长期独立约束。17w 和 17c 已计入 17f，v1.9 原区重放也须去重|
|误差与精度能否分别变化|21-a/b 先固定自行传播误差，再改变拟合权重。23-a 与 212-k 是不同范围和方向上的方差份额|条件方差中的公共项会跨源共享。不能用单源方差除以总人数证明场平均精度|
|全域母表和旧点源表有何差异|24-a、25-a、26-a、27p-a、29-e 对应先后不同入口|不能把剔除了弱形态的旧天区产出直接视为所有暗星完整度|
|哪些数字适合正式结果、讨论或附录|正式结果回接 212-c/d/e 及本轮同定义测量。讨论可用 212-f/i、215-d/e 与 222-d/f/g。附录可用 21-a、28-d/e、221-c/d 和修复记录|v2.13 以后均为局部或固定成员试验。A、B 的已见样本不是独立终验，v2.22 的面板没有替代签发 J|

## 重点效应

自行 P68 为相对实际控制值的二维残差模的第 68 百分位。位置用 mas，自行用 mas/yr。表内差统一取后减前，数值以原报告精度保存。改善率另按 100 × (1 − 后/前) 计算，不能混用分母。历史重抽区间保留各自的符号、尺度和分组。未写明星等系统时务必读回原始表头。n 默认是对象数，面积、次数、场数、配对数和注入分母在样本列单列。所有表中已有的早期参数名按当时的定义理解，尤其注意不同版本的 G、L、M 与 T。

### 关联 · 不同运动候选会多找回多少真值？

|检验号|样本|n|度量|前→后|前值|后值|差|原区间或上界|判读|
|---|---|---:|---|---|---:|---:|---:|---|---|
|[01-a](https://github.com/xiaoyunao/deep-proper-motion/blob/5de437253f372b3c8e2398de976d7ad377cc0cb4/reports/experiment_A_v0.1.md#L22)|Pal5 盲 Gaia|20|选中数|固定1″→首版运动|20|0|-20|—|冲突分量提前放弃，重做选择器|
|[02-a](https://github.com/xiaoyunao/deep-proper-motion/blob/b92912c220252349a6050ef25cdab6e711d37ded/reports/experiment_A_v0.2.md#L19)|原四场盲 Gaia|25|选中数|NSC-like→修订运动|25|22|-3|—|拥挤区仍存在多轨竞争，不能等同纯度|
|[02-c](https://github.com/xiaoyunao/deep-proper-motion/blob/b92912c220252349a6050ef25cdab6e711d37ded/reports/experiment_A_v0.2.md#L83)|RA30 注入200–2000|144|选中数|固定1″→运动检索|0|96|96|运动恢复率 Wilson 58.6 至 73.8%|修订后双巡天判据，同背景非独立天区|
|[02-d](https://github.com/xiaoyunao/deep-proper-motion/blob/b92912c220252349a6050ef25cdab6e711d37ded/reports/experiment_A_v0.2.md#L89)|RA30 注入50|36|选中数|NSC-like→运动检索|36|23|-13|运动恢复率 Wilson 47.6 至 77.5%|不利案例，运动检索未通吃|

### 时基 · 早端与重复扫描分别提供多少信息？

|检验号|样本|n|度量|前→后|前值|后值|差|原区间或上界|判读|
|---|---|---:|---|---|---:|---:|---:|---|---|
|[02-b](https://github.com/xiaoyunao/deep-proper-motion/blob/b92912c220252349a6050ef25cdab6e711d37ded/reports/experiment_A_v0.2.md#L34)|Pal5 固定亮星|20|北 NMAD|NSC 重拟合→加最早 SDSS|2.37|0.85|-1.52|—|固定身份的长时基收益|
|[03-a](https://github.com/xiaoyunao/deep-proper-motion/blob/9eacbec17f7c31041ff55be05debe277fd10dd88/reports/experiment_A_v0.3_precision.md#L11)|Pal5 同一批亮星|20|北 NMAD|加最早 SDSS→加所有 SDSS|0.85|1.34|0.49|—|重读 v0.2，重复观测未必改善|
|[05-a](https://github.com/xiaoyunao/deep-proper-motion/blob/fff92f66bc0577cbccf240ed1de8b80dfd96b4eb/reports/experiment_A_v0.5_pilot.md#L45)|EGS 暗 Gaia 21–22|73|P68|官方 NSC→盲 M3|40.10|7.70|-32.40|改善 78 至 85%|仅保留诊断，自 v1.0 起暗 Gaia 退出验收|
|[12-a](https://github.com/xiaoyunao/deep-proper-motion/blob/13d4e2966387656430ac7e112aa0d7c8bfc4d23a/reports/experiment_A_v1.2_continuous.md#L19)|连续 C 普通 QSO 21–22|1001|P68|Xiao→C0|12.17|12.68|0.51|—|普通区该档下降|
|[12-b](https://github.com/xiaoyunao/deep-proper-motion/blob/13d4e2966387656430ac7e112aa0d7c8bfc4d23a/reports/experiment_A_v1.2_continuous.md#L23)|连续 C 重复 QSO 21–22|1411|P68|Xiao→C0|5.80|3.67|-2.13|—|重复带收益较大，非随机分区|
|[13-a](https://github.com/xiaoyunao/deep-proper-motion/blob/5fba219ed2b878ed9c5f05e6c79d8de1ef347a82/reports/experiment_A_v1.3_conditions.md#L26)|连续 C 普通 QSO 21–22|1001|P68|NSC 重拟合→加最早 SDSS|61.23|13.40|-47.83|—|同一来源，不含身份恢复|
|[13-b](https://github.com/xiaoyunao/deep-proper-motion/blob/5fba219ed2b878ed9c5f05e6c79d8de1ef347a82/reports/experiment_A_v1.3_conditions.md#L29)|连续 C 重复 QSO 21–22|1411|P68|加最早 SDSS→加全部|6.98|3.67|-3.31|—|用 v1.2 同批身份拆解重复测量|
|[221-a](https://github.com/xiaoyunao/deep-proper-motion/blob/b98916ad143075a9a09b543aa935f2dd0637de0c/reports/experiment_A_v2.21_main_solution.md#L7)|A 评价亮星留扫|988|位置 P68|J→T10|58.46|47.06|-11.40|—|早端施加，仍需双端构建|
|[221-b](https://github.com/xiaoyunao/deep-proper-motion/blob/b98916ad143075a9a09b543aa935f2dd0637de0c/reports/experiment_A_v2.21_main_solution.md#L7)|A 评价亮星留夜|1610|位置 P68|J→T01|26.70|26.81|0.11|—|晚端单独施加无优势|

### 参考 · 改变公共参考平移或局部网有什么影响？

|检验号|样本|n|度量|前→后|前值|后值|差|原区间或上界|判读|
|---|---|---:|---|---|---:|---:|---:|---|---|
|[04-a](https://github.com/xiaoyunao/deep-proper-motion/blob/ed5403ac5e2a60656220196dae2a00cb17ccdeca/reports/experiment_A_v0.4_nsc.md#L11)|赤道同源亮星|47|P68|官方 NSC→M3|1.904|1.752|-0.152|改善 −20 至 24%|同源重抽，增益未分辨|
|[04-b](https://github.com/xiaoyunao/deep-proper-motion/blob/ed5403ac5e2a60656220196dae2a00cb17ccdeca/reports/experiment_A_v0.4_nsc.md#L12)|北天同源亮星|40|P68|官方 NSC→M3|20.107|2.658|-17.449|改善 81 至 91%|长基线且多项变化，不能归因于单一项|
|[09-a](https://github.com/xiaoyunao/deep-proper-motion/blob/3537ad484b029c5ddce1edf2b17082598fc80a81/reports/experiment_A_v0.9_exposure.md#L54)|重复区 QSO 22–23|164|P68|C0→C1|4.84|4.22|-0.62|—|重复丰富场，须检验场边界|
|[10-a](https://github.com/xiaoyunao/deep-proper-motion/blob/428f1c5fbd1cdbeb41c6a1afcd72c694ca166785/reports/experiment_A_v1.0_validation.md#L77)|北外侧 QSO 21–23|262|P68|C0→C1|12.16|10.52|-1.64|改善 7.5 至 19.6%|对象区间，不代表独立扫描|
|[214-a](https://github.com/xiaoyunao/deep-proper-motion/blob/ae812f75edbce1a337197b778d38204a75545a50/reports/experiment_A_v2.14_calibration_frame_resolution.md#L62)|新身份 QSO|4678|A−G 北|关 γ→开 γ|0.995|0.222|-0.773|开 γ 块区间 0.042 至 0.367|类间常量解释部分早晚端偏移|
|[215-a](https://github.com/xiaoyunao/deep-proper-motion/blob/7e271d30d5d4d7c63fbc2181a5188e4fa481a88b/reports/experiment_A_v2.15_network_response.md#L23)|固定 QSO 21–22|3501|P68|J→局部 L|6.671|6.216|-0.455|块重抽变化 −9.21 至 −4.33%|参考网络贡献，区别静态色项 L|
|[216-a](https://github.com/xiaoyunao/deep-proper-motion/blob/a22a9dc6b1ba117412e77c7ae76a6afd52924f5e/reports/experiment_A_v2.16_local_frame.md#L61)|新区域 QSO 21–22|3015|P68|J→局部|6.286|5.740|-0.546|变化 −12.20 至 −5.89%|移窗存在接缝，不能直接拼接|
|[216-b](https://github.com/xiaoyunao/deep-proper-motion/blob/a22a9dc6b1ba117412e77c7ae76a6afd52924f5e/reports/experiment_A_v2.16_local_frame.md#L62)|新区域 QSO 22–23|2419|P68|J→局部|9.626|9.332|-0.294|变化 −6.91 至 −1.93%|局部散布改善，仍有北偏|
|[222-a](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/reports/experiment_A_v2.22_final_choice.md#L23)|A 评价 QSO 21–22|1202|P68|J→T|5.828|4.965|-0.863|改善 10.00 至 19.62%|同源已见回接，非新盲测|
|[222-b](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/reports/experiment_A_v2.22_final_choice.md#L24)|A 评价 QSO 22–23|927|P68|J→T|9.241|8.730|-0.511|改善 −1.52 至 12.58%|C 无合格对象，终选 J|
|[222-c](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/reports/experiment_A_v2.22_final_choice.md#L24)|A 评价 QSO 22–23|927|P68|H free→H Gaia|8.790|8.655|-0.135|—|单场点值不能证明替换资格|
|[215-c](https://github.com/xiaoyunao/deep-proper-motion/blob/7e271d30d5d4d7c63fbc2181a5188e4fa481a88b/reports/experiment_A_v2.15_network_response.md#L24)|固定 QSO 22–23|2674|P68|J→局部 L|10.622|10.319|-0.303|块重抽变化 −4.92 至 −0.58%|仅局部网，非完整 G|
|[212-j](https://github.com/xiaoyunao/deep-proper-motion/blob/80abbf53e37683db73ca93fe14db7f826db635a4/reports/experiment_A_v2.12_unified_calibration.md#L113)|联合留出单一参考星系|13509188|P68|C0→J|9.393|9.374|-0.019|—|无强变化，不能替代点源空间零点|
|[222-h](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/reports/experiment_A_v2.22_final_choice.md#L24)|A 评价 QSO 22–23|927|P68|T10→T|8.767|8.730|-0.037|—|晚端的边际收益弱，同人变化 RMS 达0.468|
|[222-i](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/reports/experiment_A_v2.22_final_choice.md#L24)|A 评价 QSO 22–23|927|P68|H gal→H free|8.821|8.790|-0.031|—|自由星轨迹用修复后的结果，非独立盲测|
|[222-j](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/reports/experiment_A_v2.22_final_choice.md#L28)|B 外区 QSO 22–23，148回退|356|P68|J→T|6.705|5.210|-1.495|改善 −3.28 至 47.88%|迁移未分辨|
|[222-l](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/reports/experiment_A_v2.22_final_choice.md#L90)|开发分量异常参考单删|1|位置台阶|星系网含异常源→单删|283|−11|-294|—|压力测试近似值，未动主样本|

### 误差 · 名义协方差如何对应真实散布？

|检验号|样本|n|度量|前→后|前值|后值|差|原区间或上界|判读|
|---|---|---:|---|---|---:|---:|---:|---|---|
|[06-a](https://github.com/xiaoyunao/deep-proper-motion/blob/42d5271510a80b357c9bd206882b1e338b6741f4/reports/experiment_A_v0.6_astrometry.md#L13)|G09 QSO 22–23|49|P68|W0→W1|7.63|8.16|0.53|改善 −17.5 至 15.5%|未知稳健收益，保留 W0|
|[23-a](https://github.com/xiaoyunao/deep-proper-motion/blob/85e7040aa1e663b760f298b2bb1e5df8498d9cc6/reports/experiment_A_v2.3_faint_star.md#L43)|八核固定暗源 22–23|528|东方差占比 %|NSC→SDSS|24.98|75.02|50.04|—|两分项对照，无干预含义，非全部源|
|[218-a](https://github.com/xiaoyunao/deep-proper-motion/blob/bb3d50e131c617f23f1200b01a5543d3c0497acc/reports/experiment_A_v2.18_fixed_T.md#L32)|追加 QSO 22–23|210|P68|J→T|11.92|11.82|-0.10|改善 −6.12 至 5.57%|最暗档改善未分辨，保留 J|
|[222-e](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/reports/experiment_A_v2.22_final_choice.md#L116)|A 评价 QSO 22–23|927|东 1σ %|T E0→T E1|74.54|67.75|-6.79|—|亮星及星系保护失败，不采用缩放|
|[218-b](https://github.com/xiaoyunao/deep-proper-motion/blob/bb3d50e131c617f23f1200b01a5543d3c0497acc/reports/experiment_A_v2.18_fixed_T.md#L76)|追加同晚重复点源|1583|东 1σ %|F→N|68.79|68.98|0.19|—|不能归为纯大气共同项|
|[212-k](https://github.com/xiaoyunao/deep-proper-motion/blob/80abbf53e37683db73ca93fe14db7f826db635a4/reports/experiment_A_v2.12_unified_calibration.md#L83)|主区联合多历元 22–23 哈希抽1/128|569268|北方差占比 %|NSC→SDSS|21.7|57.9|36.2|—|两端对应份额中位，无干预含义|

### 覆盖 · 哪些来源与天区得到合格解或精度增益？

|检验号|样本|n|度量|前→后|前值|后值|差|原区间或上界|判读|
|---|---|---:|---|---|---:|---:|---:|---|---|
|[07-a](https://github.com/xiaoyunao/deep-proper-motion/blob/6ed6047adb0eb06f74d1570d11647e327f64f329/reports/experiment_A_v0.7_regional.md#L47)|盲 QSO 22–23，3 块|140|P68|官方 NSC→W0|18.63|6.68|-11.95|改善 59 至 83%|有效物理块少，不能代表全域|
|[08-a](https://github.com/xiaoyunao/deep-proper-motion/blob/f71fc8a4b7e19d605e332eca455cc84be62ef066/reports/experiment_A_v0.8_spatial.md#L7)|盲 QSO 22–23，3 块|140|P68|官方 NSC→W0|18.63|6.68|-11.95|改善 59 至 83%|重读 v0.7，16 核心空间认证均未过|
|[17w-a](https://github.com/xiaoyunao/deep-proper-motion/blob/ebe0cf1d6c504d0cfb3b2dca824570a44627c964/reports/experiment_A_v1.7_wide_production.md#L75)|广域首阶段，名义平方度|1047.672|解数|物理 r→全 NSC|4651262|6071123|1419861|—|累计含旧核心重放|
|[17c-a](https://github.com/xiaoyunao/deep-proper-motion/blob/b93cf4f43339cded80b9efaa7eeb0671e2c0a6ae/reports/experiment_A_v1.7_continuation.md#L14)|五新窗，名义平方度|302.415|解数|物理 r→全 NSC|1198587|1514096|315509|—|只计新范围|
|[17f-a](https://github.com/xiaoyunao/deep-proper-motion/blob/2e4a04a902151ea97e2dd2c3dba647efa9f92503/reports/experiment_A_v1.7_2154.md#L14)|广域累计，名义平方度|2154.184|解数|物理 r→全 NSC|8845816|11862169|3016353|—|包括上述范围，不能再加总|
|[18-a](https://github.com/xiaoyunao/deep-proper-motion/blob/1b187dd6d2bcd09506ea3cef19761685251e0f22/reports/experiment_A_v1.8_catalogue_quality.md#L12)|盲三方 QSO 22–23|15339|P68|Xiao→全 NSC|11.068|7.951|-3.117|—|与已知位置样本分开|
|[19-a](https://github.com/xiaoyunao/deep-proper-motion/blob/0568500ca2734c13000b2cd90bd2eb23f48689e4/reports/experiment_A_v1.9_next_production.md#L58)|新区已知位置 QSO 22–23|11679|P68|Xiao→全 NSC|9.31|8.36|-0.95|—|已知位置控制，不能解读盲恢复|
|[20-a](https://github.com/xiaoyunao/deep-proper-motion/blob/27385ca1e1d10e723776e7aeee22e47c402a3710/reports/experiment_A_v2.0_science_usability.md#L16)|累计盲三方 QSO 22–23|19884|P68|Xiao→全 NSC|10.389|7.863|-2.526|—|严格交集，包含旧区|
|[20-b](https://github.com/xiaoyunao/deep-proper-motion/blob/27385ca1e1d10e723776e7aeee22e47c402a3710/reports/experiment_A_v2.0_science_usability.md#L18)|新区盲三方 QSO 22–23|4545|P68|Xiao→全 NSC|8.432|7.637|-0.795|—|与 v1.9 已知位置的选择不同|
|[24-a](https://github.com/xiaoyunao/deep-proper-motion/blob/54c9ce5286b8b74797cf1bcc69c8b177fbcb0f26/reports/experiment_A_v2.4_full_footprint.md#L14)|旧点源倾向三方 QSO 22–23|62190|P68|Xiao→多历元|10.38|7.92|-2.46|—|旧样本，不能替代全形态|
|[27p-a](https://github.com/xiaoyunao/deep-proper-motion/blob/b0ea1fc5f9ba93094310e4bc66386bb797c091de/reports/experiment_A_v2.7_integrated_production.md#L31)|主区联合 QSO 22–23|542750|P68|Xiao→地基联合|13.08|11.67|-1.41|—|含双历元，尚未运动修订|
|[210-a](https://github.com/xiaoyunao/deep-proper-motion/blob/145121a0be57be29a4c8d6152fa66ca17d75b8c1/reports/experiment_A_v2.10_chromatic_closure.md#L34)|主区联合多历元 QSO 22–23|505907|P68|Xiao→C0|12.487|10.719|-1.768|—|与 v2.12 同口径需另核身份|
|[212-c](https://github.com/xiaoyunao/deep-proper-motion/blob/80abbf53e37683db73ca93fe14db7f826db635a4/reports/experiment_A_v2.12_unified_calibration.md#L105)|主区联合多历元 QSO 21–22|840852|P68|Xiao→J|7.718|6.939|-0.779|—|只适用共同源|
|[212-d](https://github.com/xiaoyunao/deep-proper-motion/blob/80abbf53e37683db73ca93fe14db7f826db635a4/reports/experiment_A_v2.12_unified_calibration.md#L106)|主区联合多历元 QSO 22–23|505907|P68|Xiao→J|12.487|10.641|-1.846|—|静止点源，非暗星绝对零点|
|[212-e](https://github.com/xiaoyunao/deep-proper-motion/blob/80abbf53e37683db73ca93fe14db7f826db635a4/reports/experiment_A_v2.12_unified_calibration.md#L107)|主区联合多历元 QSO 23–23.5|44213|P68|Xiao→J|15.948|14.312|-1.636|—|最暗档尾部风险|
|[08-b](https://github.com/xiaoyunao/deep-proper-motion/blob/f71fc8a4b7e19d605e332eca455cc84be62ef066/reports/experiment_A_v0.8_spatial.md#L88)|累计普通场 QSO 22–23|473|P68|官方 NSC→W0|23.91|7.32|-16.59|改善 65 至 86%|后续 v0.9 引用同批，零点未认证|
|[17f-b](https://github.com/xiaoyunao/deep-proper-motion/blob/2e4a04a902151ea97e2dd2c3dba647efa9f92503/reports/experiment_A_v1.7_2154.md#L13)|该批新增，名义平方度|804.097|解数|物理 r→全 NSC|2996253|4279522|1283269|—|已计入累计|
|[01-b](https://github.com/xiaoyunao/deep-proper-motion/blob/5de437253f372b3c8e2398de976d7ad377cc0cb4/reports/experiment_A_v0.1.md#L11)|8曝光15 CCD，开发锥检测|134|检测数|对象索引→曝光回取|134|134|0|—|仅覆盖抽样，不证明全域完整|
|[212-p](https://github.com/xiaoyunao/deep-proper-motion/blob/80abbf53e37683db73ca93fe14db7f826db635a4/reports/v212_science_tables.md#L40)|主区联合双历元 QSO 21–22|6031|P68|Xiao→J|10.042|13.464|3.422|—|双历元比外表差|
|[212-q](https://github.com/xiaoyunao/deep-proper-motion/blob/80abbf53e37683db73ca93fe14db7f826db635a4/reports/v212_science_tables.md#L41)|主区联合双历元 QSO 22–23|16984|P68|Xiao→J|13.468|16.277|2.809|—|双历元比外表差|
|[212-r](https://github.com/xiaoyunao/deep-proper-motion/blob/80abbf53e37683db73ca93fe14db7f826db635a4/reports/v212_science_tables.md#L42)|主区联合双历元 QSO 23–23.5|933|P68|Xiao→J|17.121|19.989|2.868|—|双历元比外表差|
|[212-s](https://github.com/xiaoyunao/deep-proper-motion/blob/80abbf53e37683db73ca93fe14db7f826db635a4/reports/v212_science_tables.md#L43)|登记区联合多历元 QSO 21–22|876488|P68|NSC→J|36.397|6.930|-29.467|—|只适用 NSC 配对交集|
|[212-t](https://github.com/xiaoyunao/deep-proper-motion/blob/80abbf53e37683db73ca93fe14db7f826db635a4/reports/v212_science_tables.md#L44)|登记区联合多历元 QSO 22–23|523147|P68|NSC→J|47.541|10.717|-36.824|—|不与 Xiao 共用分母|
|[212-u](https://github.com/xiaoyunao/deep-proper-motion/blob/80abbf53e37683db73ca93fe14db7f826db635a4/reports/v212_science_tables.md#L45)|登记区联合多历元 QSO 23–23.5|49138|P68|NSC→J|82.762|14.501|-68.261|—|控制外表大误差尾|
|[212-v](https://github.com/xiaoyunao/deep-proper-motion/blob/80abbf53e37683db73ca93fe14db7f826db635a4/reports/v212_science_tables.md#L49)|登记区仅 NSC QSO 21–22|74852|P68|NSC→J|29.568|29.915|0.347|—|缺早端，同源损失|
|[212-w](https://github.com/xiaoyunao/deep-proper-motion/blob/80abbf53e37683db73ca93fe14db7f826db635a4/reports/v212_science_tables.md#L50)|登记区仅 NSC QSO 22–23|167002|P68|NSC→J|45.826|44.685|-1.141|—|差异小，不与 Xiao 比较|
|[212-x](https://github.com/xiaoyunao/deep-proper-motion/blob/80abbf53e37683db73ca93fe14db7f826db635a4/reports/v212_science_tables.md#L51)|登记区仅 NSC QSO 23–23.5|67690|P68|NSC→J|68.012|66.852|-1.160|—|差异小，QSO 不替代恒星|

### 接缝 · 边界修正能否在新场迁移？

|检验号|样本|n|度量|前→后|前值|后值|差|原区间或上界|判读|
|---|---|---:|---|---|---:|---:|---:|---|---|
|[11-a](https://github.com/xiaoyunao/deep-proper-motion/blob/ce8b8ea53bc015b2ca48cd5e6e0668cca6df5442/reports/experiment_A_v1.1_overlap.md#L17)|重复区留出星系34 run配对|549|位置 P68|C0→C1b|39.21|58.64|19.43|—|跨 field 残差变大，不采用细粒度校准|
|[217-a](https://github.com/xiaoyunao/deep-proper-motion/blob/f7df2f6625f92441efd8c55c63557a63bcc8b8e5/reports/experiment_A_v2.17_anchored_local.md#L15)|新区域 QSO 21–22|2504|P68|J→T|6.909|5.838|-1.071|改善 11.51 至 18.27%|锚定网络，先看新天区|
|[217-b](https://github.com/xiaoyunao/deep-proper-motion/blob/f7df2f6625f92441efd8c55c63557a63bcc8b8e5/reports/experiment_A_v2.17_anchored_local.md#L16)|新区域 QSO 22–23|1891|P68|J→T|10.176|9.698|-0.478|改善 3.15 至 8.27%|最暗档收益较小|
|[11-b](https://github.com/xiaoyunao/deep-proper-motion/blob/ce8b8ea53bc015b2ca48cd5e6e0668cca6df5442/reports/experiment_A_v1.1_overlap.md#L21)|独立南场4个 run，留出星系对|85|位置 P68|C0→C1b|35.95|47.81|11.86|—|重叠约束未解决退化|

### 波段 · 加入同夜和跨年波段是否同样有效？

|检验号|样本|n|度量|前→后|前值|后值|差|原区间或上界|判读|
|---|---|---:|---|---|---:|---:|---:|---|---|
|[14-a](https://github.com/xiaoyunao/deep-proper-motion/blob/b23f8efb3bedb0164ff66550f84c6652715fe92c/reports/experiment_A_v1.4_allband.md#L65)|B QSO 22–23|24|P68|r→多带|11.025|11.839|0.814|—|同源最暗档未改善|
|[14-b](https://github.com/xiaoyunao/deep-proper-motion/blob/b23f8efb3bedb0164ff66550f84c6652715fe92c/reports/experiment_A_v1.4_allband.md#L67)|北一 QSO 22–23|17|P68|r→多带|12.784|11.203|-1.581|—|区域性收益，小样本|
|[15-a](https://github.com/xiaoyunao/deep-proper-motion/blob/71e41f8256365051a0d349ffe29088406823388e/reports/experiment_A_v1.5_nsc_information.md#L5)|连续 C QSO 21–22|2279|P68|r→全 NSC|11.462|9.458|-2.004|—|同一 SDSS r，合格 NSC 单曝光|
|[15-b](https://github.com/xiaoyunao/deep-proper-motion/blob/71e41f8256365051a0d349ffe29088406823388e/reports/experiment_A_v1.5_nsc_information.md#L5)|连续 C QSO 22–23|1071|P68|r→全 NSC|16.401|12.771|-3.630|—|条件精度，新增源另验|
|[16-a](https://github.com/xiaoyunao/deep-proper-motion/blob/992c9f1dc810a31cfcbee10b6eb443dbe08c638a/reports/experiment_A_v1.6_error_transfer.md#L29)|重复 C QSO 22–23|181|P68|新季及新夜→再加同夜|5.542|5.003|-0.539|—|同晚增加质心约束，不能当作新夜|
|[16-b](https://github.com/xiaoyunao/deep-proper-motion/blob/992c9f1dc810a31cfcbee10b6eb443dbe08c638a/reports/experiment_A_v1.6_error_transfer.md#L31)|B QSO 22–23|24|P68|r→多带|11.025|11.839|0.814|—|重读 v1.4，新夜后为12.008|

### 几何 · 投影度量是否改变散布或覆盖？

|检验号|样本|n|度量|前→后|前值|后值|差|原区间或上界|判读|
|---|---|---:|---|---|---:|---:|---:|---|---|
|[21-a](https://github.com/xiaoyunao/deep-proper-motion/blob/75a7abfa883a13d649719eaefe8d676e713bb3b3/reports/experiment_A_v2.1_coordinate_consistency.md#L54)|固定 QSO 21–22|524|东 1σ %|旧权→B1|54.58|71.56|16.98|B1 Wilson 67.6 至 75.3%|点估计不变，校正投影误差尺度|
|[21-b](https://github.com/xiaoyunao/deep-proper-motion/blob/75a7abfa883a13d649719eaefe8d676e713bb3b3/reports/experiment_A_v2.1_coordinate_consistency.md#L54)|固定 QSO 21–22|524|P68|B1→B2|6.283|6.172|-0.111|—|二维权重重拟合，非新增独立对象|
|[22-a](https://github.com/xiaoyunao/deep-proper-motion/blob/0320f59b972755454252a383ba1007c665c928e8/reports/experiment_A_v2.2_full_coordinate.md#L53)|固定检测 QSO 21–22|113063|P68|旧几何→新几何|6.55245|6.52446|-0.02799|—|仅相同成员，另列关联改变|

### 暗星 · 光度或外部运动能否证明暗星可用性？

|检验号|样本|n|度量|前→后|前值|后值|差|原区间或上界|判读|
|---|---|---:|---|---|---:|---:|---:|---|---|
|[22-b](https://github.com/xiaoyunao/deep-proper-motion/blob/0320f59b972755454252a383ba1007c665c928e8/reports/experiment_A_v2.2_full_coordinate.md#L152)|NGC 外环光度 22.5–23|203|恢复数|原几何→新几何|0|0|0|—|早期位置缺失，几何修复无增量|
|[25-a](https://github.com/xiaoyunao/deep-proper-motion/blob/1171b9666b015b872d4e74bff92db23211e040fe/reports/experiment_A_v2.5_all_source.md#L86)|S82 HLC 22.5–23|285|恢复数|旧入口→增量后|108|282|174|—|后数由108+174，含有限候选，非纯度|
|[26-a](https://github.com/xiaoyunao/deep-proper-motion/blob/7db7a8f216ec17397c4c6a791f8694bfd71ba4ba/reports/experiment_A_v2.6_color_completeness.md#L48)|新增长基线三方 QSO 22–23|195984|P68|Xiao→新增|10.598|9.223|-1.375|—|竞争归属，区别旧 M0|
|[215-b](https://github.com/xiaoyunao/deep-proper-motion/blob/7e271d30d5d4d7c63fbc2181a5188e4fa481a88b/reports/experiment_A_v2.15_network_response.md#L26)|HLC 22–23|502|P68|J→局部 L|18.850|18.864|0.014|块重抽变化 −1.69 至 2.43%|外表差，没有稳定迁移|
|[23-b](https://github.com/xiaoyunao/deep-proper-motion/blob/85e7040aa1e663b760f298b2bb1e5df8498d9cc6/reports/experiment_A_v2.3_faint_star.md#L80)|像素移动注入，各组150|150|通过数|孤立→近邻|49|55|6|—|邻源组东向区间只覆盖9/55，不能用通过数单独判断|
|[212-l](https://github.com/xiaoyunao/deep-proper-motion/blob/80abbf53e37683db73ca93fe14db7f826db635a4/reports/experiment_A_v2.12_unified_calibration.md#L119)|HLC 主区联合 外部 r 21–22|285495|P68|C0→J|12.85|12.81|-0.04|—|共享 SDSS，差模不能分摊至单一目录|
|[212-m](https://github.com/xiaoyunao/deep-proper-motion/blob/80abbf53e37683db73ca93fe14db7f826db635a4/reports/experiment_A_v2.12_unified_calibration.md#L120)|HLC 主区联合 外部 r 22–23|49884|P68|C0→J|21.47|21.43|-0.04|—|两轴中位约 −0.82 和 +1.00，ρ=0 覆盖低|
|[212-n](https://github.com/xiaoyunao/deep-proper-motion/blob/80abbf53e37683db73ca93fe14db7f826db635a4/reports/experiment_A_v2.12_unified_calibration.md#L121)|GPS1+ 主区联合 外部 r 21–22|138155|P68|C0→J|32.57|32.47|-0.10|—|北向色斜率 +0.536 改为 +0.063|
|[212-o](https://github.com/xiaoyunao/deep-proper-motion/blob/80abbf53e37683db73ca93fe14db7f826db635a4/reports/experiment_A_v2.12_unified_calibration.md#L122)|GPS1+ 主区联合 外部 r 22–23|14103|P68|C0→J|43.38|43.38|0.00|—|北向色斜率减小但差模按原精度未变|

### 颜色 · 几何色项与固定响应如何传至自行？

|检验号|样本|n|度量|前→后|前值|后值|差|原区间或上界|判读|
|---|---|---:|---|---|---:|---:|---:|---|---|
|[22g-a](https://github.com/xiaoyunao/deep-proper-motion/blob/9a7d7db34052219cc328d0f028216d41a2491e62/reports/experiment_B_v2.2_stellar_g.md#L3)|DECam g 1309 星17夜，配对|6303|位置 P68|原始→天顶项|52.53|48.18|-4.35|—|同星相对色导数，东向截距未改善|
|[27u-a](https://github.com/xiaoyunao/deep-proper-motion/blob/a2d030b4c6643c80c374a5aa879752f934f4db20/reports/experiment_A_v2.7_unified_main.md#L35)|旧参考候选 QSO 21–22|2991|P68|原始→DCR 试验|7.119|6.980|-0.139|—|早期参考架，非最终采用值|
|[29-c](https://github.com/xiaoyunao/deep-proper-motion/blob/bfb92a0c827652caf1e51438c5cbf3e9c85e9d49/reports/experiment_A_v2.9_chromatic.md#L65)|终验 QSO 22–23|26083|P68|C0→试验|10.379|10.342|-0.037|—|仅25805有支持，全分母保留|
|[211-a](https://github.com/xiaoyunao/deep-proper-motion/blob/7ba537d092a02711da6ef7eaeec86cfd84dcef5e/reports/experiment_A_v2.11_final_chromatic.md#L32)|确认 QSO 22–23|32291|P68|C0→候选|11.706|11.660|-0.046|—|北偏反号，跨夜正交响应超界，保留 C0|
|[212-a](https://github.com/xiaoyunao/deep-proper-motion/blob/80abbf53e37683db73ca93fe14db7f826db635a4/reports/experiment_A_v2.12_unified_calibration.md#L25)|同带天顶几何独立 g 留夜次数|10621|位置 P68|C0→稳健 D|87.11|77.14|-9.97|—|一次测量，不等于独立星数|
|[212-b](https://github.com/xiaoyunao/deep-proper-motion/blob/80abbf53e37683db73ca93fe14db7f826db635a4/reports/experiment_A_v2.12_unified_calibration.md#L56)|主档确认 QSO|52406|场 RMS|C0→J|1.3294|1.0180|-0.3114|正式配对变化上界 −0.0926|同人复读。快速预测1.0155不能替代部署|
|[213-a](https://github.com/xiaoyunao/deep-proper-motion/blob/4c07bbc068874b83f38ca28c5f14f62d4e0df78d/reports/experiment_A_v2.13_stellar_calibration.md#L39)|DECam i 恒星 i−z 228夜|11043|天顶斜率|J→G|−16.4|−2.9|13.5|—|位置导数改善，独立夜另列，星数见 v213_position|
|[220-a](https://github.com/xiaoyunao/deep-proper-motion/blob/38686b07ffc3470eec1ec2ef24d2550fcd2226e9/reports/experiment_A_v2.20_matched_calibration.md#L17)|评价亮星|1612|P68|发布位置→J|4.392|3.986|-0.406|—|固定检测逐项累积，不能重复计作独立验证|
|[220-b](https://github.com/xiaoyunao/deep-proper-motion/blob/38686b07ffc3470eec1ec2ef24d2550fcd2226e9/reports/experiment_A_v2.20_matched_calibration.md#L20)|评价亮星|1612|P68|点源 k 后→静态 L 后|4.044|4.043|-0.001|—|静态颜色边际收益很小|
|[27u-b](https://github.com/xiaoyunao/deep-proper-motion/blob/a2d030b4c6643c80c374a5aa879752f934f4db20/reports/experiment_A_v2.7_unified_main.md#L36)|旧参考候选 QSO 22–23|558|北中位|原始→DCR 试验|0.293|0.566|0.273|绝对变化 −0.346 至 +0.491|117个早扫，最暗档未通过|
|[212-f](https://github.com/xiaoyunao/deep-proper-motion/blob/80abbf53e37683db73ca93fe14db7f826db635a4/reports/experiment_A_v2.12_unified_calibration.md#L93)|确认 QSO 23–23.5|1559|P68|C0→J|16.069|16.408|0.339|—|最暗档 P68 和尾部均有损失，不能用全样本掩盖|
|[213-b](https://github.com/xiaoyunao/deep-proper-motion/blob/4c07bbc068874b83f38ca28c5f14f62d4e0df78d/reports/experiment_A_v2.13_stellar_calibration.md#L37)|DECam g 恒星 g−r 361夜|22276|天顶斜率|J→G|2.0|−1.3|-3.3|—|响应依赖代理色，不直接比较不同带幅度|
|[213-c](https://github.com/xiaoyunao/deep-proper-motion/blob/4c07bbc068874b83f38ca28c5f14f62d4e0df78d/reports/experiment_A_v2.13_stellar_calibration.md#L9)|J 确认 QSO 北向22–23|27227|北星等斜率|C0→J|0.346|0.439|0.093|—|重引 v2.12，北向趋势未改善|
|[28-d](https://github.com/xiaoyunao/deep-proper-motion/blob/f4aaecac9132249feac98791d3d1bb8593521cc4/reports/experiment_A_v2.8_calibration_and_motion.md#L11)|原登记 QSO 21–22，105 run|5142|北中位|C0→DCR|−0.419|−0.104|0.315|扫描重抽绝对变化上界 −0.209|端点恢复，旧参考|
|[28-e](https://github.com/xiaoyunao/deep-proper-motion/blob/f4aaecac9132249feac98791d3d1bb8593521cc4/reports/experiment_A_v2.8_calibration_and_motion.md#L12)|原登记 QSO 22–23，99 run|3367|北中位|C0→DCR|−0.317|0.047|0.364|扫描重抽绝对变化上界 +0.273|不能排除退化，拒绝该候选|
|[212-g](https://github.com/xiaoyunao/deep-proper-motion/blob/80abbf53e37683db73ca93fe14db7f826db635a4/reports/experiment_A_v2.12_unified_calibration.md#L26)|同带天顶几何 r 留夜次数|10599|位置 P68|C0→稳健 D|64.96|64.47|-0.49|—|弱于 g，同夜相关|
|[212-h](https://github.com/xiaoyunao/deep-proper-motion/blob/80abbf53e37683db73ca93fe14db7f826db635a4/reports/experiment_A_v2.12_unified_calibration.md#L27)|同带天顶几何 z 留夜次数|10281|位置 P68|C0→稳健 D|80.48|78.51|-1.97|—|不单列为 z 的自行增益|
|[212-i](https://github.com/xiaoyunao/deep-proper-motion/blob/80abbf53e37683db73ca93fe14db7f826db635a4/reports/experiment_A_v2.12_unified_calibration.md#L97)|无直接项 QSO 23–23.5|181|北中位|C0→J|0.240|0.735|0.495|—|含无核心带对象，不能全归于缺色|
|[215-d](https://github.com/xiaoyunao/deep-proper-motion/blob/7e271d30d5d4d7c63fbc2181a5188e4fa481a88b/reports/experiment_A_v2.15_network_response.md#L75)|967共同曝光组 Gaia 亮星|9306|天顶斜率|J→加 i|−18.76|−1.52|17.24|夜重抽绝对变化 −17.24 至 −14.97|重复位置有改善，不能推至暗端|
|[215-e](https://github.com/xiaoyunao/deep-proper-motion/blob/7e271d30d5d4d7c63fbc2181a5188e4fa481a88b/reports/experiment_A_v2.15_network_response.md#L76)|967共同曝光组 QSO|6528|天顶斜率|J→加 i|−6.61|10.62|17.23|夜重抽绝对变化 −13.22 至 +17.23|切平面先去中心后旋转，未确认改善|
|[222-k](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/reports/experiment_A_v2.22_final_choice.md#L112)|A 评价亮星|1612|P68|J→恒星换 kL|3.986|4.034|0.048|变化 −0.064 至 0.159|两项同换未胜 J，留夜亦无显著优势|

### 高速 · 有观测机会的高速星中多少通过身份和矢量条件？

|检验号|样本|n|度量|前→后|前值|后值|差|原区间或上界|判读|
|---|---|---:|---|---|---:|---:|---:|---|---|
|[28-a](https://github.com/xiaoyunao/deep-proper-motion/blob/f4aaecac9132249feac98791d3d1bb8593521cc4/reports/experiment_A_v2.8_calibration_and_motion.md#L85)|DR3 可搜索 50–100|231245|恢复数|旧→首次修订|159725|192158|32433|—|按外参速度，非提案速度|
|[28-b](https://github.com/xiaoyunao/deep-proper-motion/blob/f4aaecac9132249feac98791d3d1bb8593521cc4/reports/experiment_A_v2.8_calibration_and_motion.md#L86)|DR3 可搜索 100–300|42252|恢复数|旧→首次修订|3066|26254|23188|—|亮端留出，非暗端完备性|
|[28-c](https://github.com/xiaoyunao/deep-proper-motion/blob/f4aaecac9132249feac98791d3d1bb8593521cc4/reports/experiment_A_v2.8_calibration_and_motion.md#L87)|DR3 可搜索 300–1000|1557|恢复数|旧→首次修订|1|28|27|—|仅首次修订，续见 v2.9|
|[29-a](https://github.com/xiaoyunao/deep-proper-motion/blob/bfb92a0c827652caf1e51438c5cbf3e9c85e9d49/reports/experiment_A_v2.9_chromatic.md#L101)|DR3 可搜索 300–1000|1557|恢复数|首次修订→再修订|28|1235|1207|新恢复率 Wilson 77.24 至 81.26%|同一分母，原生合格仅1517|
|[29-b](https://github.com/xiaoyunao/deep-proper-motion/blob/bfb92a0c827652caf1e51438c5cbf3e9c85e9d49/reports/experiment_A_v2.9_chromatic.md#L102)|DR3 可搜索 1000–2000|25|恢复数|首次修订→再修订|0|0|0|—|原生仅22，零恢复不支持可用|
|[29-d](https://github.com/xiaoyunao/deep-proper-motion/blob/bfb92a0c827652caf1e51438c5cbf3e9c85e9d49/reports/experiment_A_v2.9_chromatic.md#L100)|DR3 可搜索 100–300|42252|恢复数|首次修订→再修订|26254|26280|26|—|分母相同，非新增验证|
|[29-e](https://github.com/xiaoyunao/deep-proper-motion/blob/bfb92a0c827652caf1e51438c5cbf3e9c85e9d49/reports/experiment_A_v2.9_chromatic.md#L82)|全母表，修订前对象|902927408|身份数|初次修订→末次修订|902927408|902921192|-6216|—|已含合并，不能把净减等同漏检|

### 群体 · 群体均值受到多强的同场偏差？

|检验号|样本|n|度量|前→后|前值|后值|差|原区间或上界|判读|
|---|---|---:|---|---|---:|---:|---:|---|---|
|[219-a](https://github.com/xiaoyunao/deep-proper-motion/blob/1c1dd50dc06b78f436826d6b543d10ed8b5d4d2a/reports/experiment_A_v2.19_release_review.md#L19)|QSO 对 0.05–0.50°|56826|点积|J→T|2.806|0.087|-2.719|绝对量变化上界 −1.242|2302 个光谱对象配对非独立|
|[219-b](https://github.com/xiaoyunao/deep-proper-motion/blob/1c1dd50dc06b78f436826d6b543d10ed8b5d4d2a/reports/experiment_A_v2.19_release_review.md#L23)|0.21° 每场5个 QSO 22–23|11|场 RMS|J→T|3.543|3.530|-0.013|绝对量变化上界 +1.035|有限成员噪声仍在|
|[222-d](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/reports/experiment_A_v2.22_final_choice.md#L124)|NGC 5466 光度亮819暗701|1520|暗减亮北|J→T|1.219|1.094|-0.125|J 0.518 至 1.772，T 0.430 至 1.664|条件于成员，仍有共同偏差|
|[219-c](https://github.com/xiaoyunao/deep-proper-motion/blob/1c1dd50dc06b78f436826d6b543d10ed8b5d4d2a/reports/experiment_A_v2.19_release_review.md#L21)|0.21° 每场10个 QSO 21–22|17|场 RMS|J→T|2.865|2.072|-0.793|绝对量变化上界 −0.066|不同于 v2.22 七场|
|[222-f](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/reports/experiment_A_v2.22_final_choice.md#L124)|QSO 21–22 每场10人|7|场 RMS|J→T|3.055|1.673|-1.382|—|同 v2.21 孔径|
|[222-g](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/reports/experiment_A_v2.22_final_choice.md#L124)|QSO 22–23 每场5人|15|场 RMS|J→T|5.837|5.696|-0.141|—|最暗档有限场变动大|

### 纠错 · 修正错误会改变点值还是仅影响传播？

|检验号|样本|n|度量|前→后|前值|后值|差|原区间或上界|判读|
|---|---|---:|---|---|---:|---:|---:|---|---|
|[221-c](https://github.com/xiaoyunao/deep-proper-motion/blob/b98916ad143075a9a09b543aa935f2dd0637de0c/reports/experiment_A_v2.21_main_solution.md#L33)|旧 all 亮星|1612|东 σ|旧符号→修正|3.5404|3.5369|-0.0035|—|点值不动，限组合试验|
|[221-d](https://github.com/xiaoyunao/deep-proper-motion/blob/b98916ad143075a9a09b543aa935f2dd0637de0c/reports/experiment_A_v2.21_main_solution.md#L33)|旧 all 亮星|1612|P68|旧开关→修正|3.742|3.768|0.026|—|早端3290次项直接改变，未改正式 J|

## 纠错与选择口径

同源对照不能按不相干的分母排序。212-c/d/e 与 212-p/q/r 是 **主区且实际用了两巡天的 J 与 Xiao 地基行**。双历元三档的 P68 依次比 Xiao 差 34.07%、20.86%、16.76%。212-s 至 212-x 使用 **NSC 的登记区**，包括扫描区外。双历元与 NSC 的交集三档仅 68、88、6，且 NSC 的 P68 为数千 mas/yr，单独保留在包内，不能做代表性收益。HLC 和 GPS1+ 按外部 r 统计，23–23.5 档仅 HLC 两个光度对象、一个联合解，GPS1+ 缺对象。该档没有充分暗星验证。


召回率始终要区分观测机会、进入拟合、身份接受和最终推荐。特别是 300–1,000 mas/yr 的 1,235 个恢复，对应 1,557 个搜索机会或 1,517 个原生合格机会。v2.9 的两种人为负控在该档均无通过。按 1/8 与 1/4 的抽样率，地基 3,569 与 DR3 辅助 1,832 目标的条件上界为 0.827% 和 0.805%。[原估计](experiment_A_v2.9_chromatic.md#L91)不能解释为实际目录的污染率。高速度真值分箱、提案速度和最后拟合速度不能互换。

接缝判据的失利、缺少独立外部运动、彩色响应在留夜上失效、群体偏差过大均保留。它们与程序或数据错误分列。下表的工作记录行号固定在当时提交，避免后续日志前插改变含义。

|阶段|类型|受影响环节|处置和有效范围|
|---|---|---|---|
|[01](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/WORKLOG.md#L2275)|失效|曝光内索引误当全局索引，125 个匹配异常|改索引并重跑留出，旧留出聚合作废，关联和时基对照保留|
|[02](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/WORKLOG.md#L2225)|失效|仅看总召回可能漏掉整个 SDSS 端|撤回两版跨巡天注入率，要求双巡天、最早 SDSS 和关键组|
|[06](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/WORKLOG.md#L2172)|重试|RERUN 字符串与阈值配置缺失|修正后重验 RA 回绕、视差和 QSO 入口|
|[09](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/WORKLOG.md#L2144)|重试|稀疏读回序列化异常|显式聚合。57 个 object 无 meas 的实情另计|
|[09](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/reports/experiment_A_v0.9_exposure.md#L3)|降级|r≥21 Gaia 的精度用途|改作诊断，暗端主验收看光谱和留出|
|[13](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/WORKLOG.md#L1608)|分母|全历元新增7479与训练新增7254|仅6687唯一回接，不能直接套用2707/7254|
|[21](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/reports/experiment_A_v2.1_coordinate_consistency.md#L9)|分母|owner 代理70119|origin 文件70120，保留一条边界差|
|[26](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/WORKLOG.md#L677)|失效|GPS1+ 旧接口空统计|122/128 场读回159949个唯一匹配，6场仍缺|
|[26](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/WORKLOG.md#L665)|重试|历史三核心缺后期 sdss.csv 布局|原始历元与检测单独核验，保留旧输入支持限制|
|[27p](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/WORKLOG.md#L406)|重试|短时基协方差外推舍入|失败路径改为直接影响矩阵传播|
|[28](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/reports/experiment_A_v2.8_calibration_and_motion.md#L16)|失效|试验默认读入地址造成两档 QSO 空分母|按签名收回561个错放拟合和16个补做，787个来源得到5142和3367个独立扫描 QSO|
|[213](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/WORKLOG.md#L163)|重试|参考网十步末变化约40 mas|校验强连接并允许65步，19个子图均小于0.015 mas|
|[215](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/WORKLOG.md#L109)|失效|把 QSO 绝对坐标先旋转后去中心|改同源先去中心。旧方向诊断作废，PM 未受影响|
|[216](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/WORKLOG.md#L94)|重试|锚星缺时间字段|保留纯星系已完成块，补齐输入列后续跑|
|[221](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/WORKLOG.md#L16)|失效|配平分母索引错位，8和18场缺旧网与时基约束|按行对齐，复用原7和15场，原 J 不变|
|[221](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/reports/experiment_A_v2.21_main_solution.md#L34)|失效|试验组合早端 M 未生效|修正后直接改变3290/3926，亮星 P68 3.742→3.768|
|[221](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/reports/experiment_A_v2.21_main_solution.md#L35)|失效|试验锚扰动符号|只改传播后东 σ 3.5404→3.5369，名义值不动|
|[222](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/reports/experiment_A_v2.22_final_choice.md#L92)|失效|自由星网一分量时间消元不稳，导数差0.001194|按源居中缩放，同成员重放305和147条。两表 H_free 最大差31.66和28.74 mas/yr|
|[222](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/WORKLOG.md#L3)|重试|迁移试验的整夜索引|转数组重验，最终 J 零差及覆盖见签出|

**同域本地副本核对。** 六份 v2.12 未跟踪的旧解压表（directions_final、external、gmaps、maps、sky、support）与受控压缩表解压后逐字节相同。另有一个 v2.15 未跟踪的旧方向结果，源文件摘要 `f47e3294…`。在同样 967 个曝光组、6,528 个 QSO、49,288 次位置上，无效的 J 和 J 加 i 斜率为 +0.2354、+17.4671 mas/mag。改为同源先去中心后分别为 −6.6089、+10.6228，见检验 215-e。Gaia 组未变。旧值仅用于解释撤回，不用于科学评价。证据包只保留该版本的聚合数字和摘要。


### 未执行的路径

- 23　415 个外环目标扩展像素拟合。早期接框架、偏差和覆盖未共同通过。
- 211　候选全域替换 C0。跨夜正交响应增量 0.893 超过 0.5 mas/mag。
- 219　COSMOS 全体独立逐星 PM 比较。有测光机会，缺可核对的 JSP 运动和误差。
- 221　H 计算。早端简化未过保护。H 后由 v2.22 在冻结样本实际执行。
- 222　C 跨域光谱终验。56 个候选块冻结光谱配对 0，不能把 B 外区改名作为新证据。
- 222　全域替换 J/W/E0。独立支持和保护失败，已关闭选型。

## 版本、复算入口和原始证据

|阶段|报告末次修订|节索引|公开汇总文件|代表实现|阶段原账 CPU 节点小时|
|---|---|---:|---:|---|---:|
|[01](https://github.com/xiaoyunao/deep-proper-motion/blob/5de437253f372b3c8e2398de976d7ad377cc0cb4/reports/experiment_A_v0.1.md)|5de43725|5|17|[associate](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/associate.py)|—|
|[02](https://github.com/xiaoyunao/deep-proper-motion/blob/b92912c220252349a6050ef25cdab6e711d37ded/reports/experiment_A_v0.2.md)|b92912c2|8|35|[validation](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/validation.py)|—|
|[03](https://github.com/xiaoyunao/deep-proper-motion/blob/9eacbec17f7c31041ff55be05debe277fd10dd88/reports/experiment_A_v0.3_precision.md)|9eacbec1|6|10|[precision_v03](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/precision_v03.py)|—|
|[04](https://github.com/xiaoyunao/deep-proper-motion/blob/ed5403ac5e2a60656220196dae2a00cb17ccdeca/reports/experiment_A_v0.4_nsc.md)|ed5403ac|5|11|[dark_precision](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/dark_precision.py)|—|
|[05](https://github.com/xiaoyunao/deep-proper-motion/blob/fff92f66bc0577cbccf240ed1de8b80dfd96b4eb/reports/experiment_A_v0.5_pilot.md)|fff92f66|6|12|[pilot_validation](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/pilot_validation.py)|—|
|[06](https://github.com/xiaoyunao/deep-proper-motion/blob/42d5271510a80b357c9bd206882b1e338b6741f4/reports/experiment_A_v0.6_astrometry.md)|42d52715|6|7|[astrometry_weights](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/astrometry_weights.py)|—|
|[07](https://github.com/xiaoyunao/deep-proper-motion/blob/6ed6047adb0eb06f74d1570d11647e327f64f329/reports/experiment_A_v0.7_regional.md)|6ed6047a|8|48|[regional_validation](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/regional_validation.py)|—|
|[08](https://github.com/xiaoyunao/deep-proper-motion/blob/f71fc8a4b7e19d605e332eca455cc84be62ef066/reports/experiment_A_v0.8_spatial.md)|f71fc8a4|11|22|[spatial_audit](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/spatial_audit.py)|—|
|[09](https://github.com/xiaoyunao/deep-proper-motion/blob/3537ad484b029c5ddce1edf2b17082598fc80a81/reports/experiment_A_v0.9_exposure.md)|3537ad48|8|8|[exposure_model](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/exposure_model.py)|—|
|[10](https://github.com/xiaoyunao/deep-proper-motion/blob/428f1c5fbd1cdbeb41c6a1afcd72c694ca166785/reports/experiment_A_v1.0_validation.md)|428f1c5f|11|11|[validation_shared](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/validation_shared.py)|—|
|[11](https://github.com/xiaoyunao/deep-proper-motion/blob/ce8b8ea53bc015b2ca48cd5e6e0668cca6df5442/reports/experiment_A_v1.1_overlap.md)|ce8b8ea5|6|8|[fixed_reference_overlap](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/fixed_reference_overlap.py)|—|
|[12](https://github.com/xiaoyunao/deep-proper-motion/blob/13d4e2966387656430ac7e112aa0d7c8bfc4d23a/reports/experiment_A_v1.2_continuous.md)|13d4e296|12|29|[continuous_summary](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/continuous_summary.py)|—|
|[13](https://github.com/xiaoyunao/deep-proper-motion/blob/5fba219ed2b878ed9c5f05e6c79d8de1ef347a82/reports/experiment_A_v1.3_conditions.md)|5fba219e|21|55|[continuous_conditions](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/continuous_conditions.py)|—|
|[14](https://github.com/xiaoyunao/deep-proper-motion/blob/b23f8efb3bedb0164ff66550f84c6652715fe92c/reports/experiment_A_v1.4_allband.md)|b23f8efb|16|20|[allband_diagnostics](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/allband_diagnostics.py)|—|
|[15](https://github.com/xiaoyunao/deep-proper-motion/blob/71e41f8256365051a0d349ffe29088406823388e/reports/experiment_A_v1.5_nsc_information.md)|71e41f82|12|19|[nsc_information](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/nsc_information.py)|—|
|[16](https://github.com/xiaoyunao/deep-proper-motion/blob/992c9f1dc810a31cfcbee10b6eb443dbe08c638a/reports/experiment_A_v1.6_error_transfer.md)|992c9f1d|10|15|[nsc_transfer_audit](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/nsc_transfer_audit.py)|—|
|[17w](https://github.com/xiaoyunao/deep-proper-motion/blob/ebe0cf1d6c504d0cfb3b2dca824570a44627c964/reports/experiment_A_v1.7_wide_production.md)|ebe0cf1d|14|66|[nsc_science_catalogue](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/nsc_science_catalogue.py)|—|
|[17c](https://github.com/xiaoyunao/deep-proper-motion/blob/b93cf4f43339cded80b9efaa7eeb0671e2c0a6ae/reports/experiment_A_v1.7_continuation.md)|b93cf4f4|5|66|[nsc_science_catalogue](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/nsc_science_catalogue.py)|—|
|[17f](https://github.com/xiaoyunao/deep-proper-motion/blob/2e4a04a902151ea97e2dd2c3dba647efa9f92503/reports/experiment_A_v1.7_2154.md)|2e4a04a9|5|66|[nsc_science_catalogue](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/nsc_science_catalogue.py)|—|
|[18](https://github.com/xiaoyunao/deep-proper-motion/blob/1b187dd6d2bcd09506ea3cef19761685251e0f22/reports/experiment_A_v1.8_catalogue_quality.md)|1b187dd6|5|3|[blind_catalogue_quality](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/blind_catalogue_quality.py)|—|
|[19](https://github.com/xiaoyunao/deep-proper-motion/blob/0568500ca2734c13000b2cd90bd2eb23f48689e4/reports/experiment_A_v1.9_next_production.md)|0568500c|9|11|[production_replay_readout](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/production_replay_readout.py)|—|
|[20](https://github.com/xiaoyunao/deep-proper-motion/blob/27385ca1e1d10e723776e7aeee22e47c402a3710/reports/experiment_A_v2.0_science_usability.md)|27385ca1|13|16|[science_replay](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/science_replay.py)|—|
|[21](https://github.com/xiaoyunao/deep-proper-motion/blob/75a7abfa883a13d649719eaefe8d676e713bb3b3/reports/experiment_A_v2.1_coordinate_consistency.md)|75a7abfa|14|29|[coordinate_readout](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/coordinate_readout.py)|—|
|[22g](https://github.com/xiaoyunao/deep-proper-motion/blob/9a7d7db34052219cc328d0f028216d41a2491e62/reports/experiment_B_v2.2_stellar_g.md)|9a7d7db3|3|7|[stellar_g_mechanism_v22](https://github.com/xiaoyunao/deep-proper-motion/blob/9a7d7db34052219cc328d0f028216d41a2491e62/src/deep_pm/stellar_g_mechanism_v22.py)|—|
|[22](https://github.com/xiaoyunao/deep-proper-motion/blob/0320f59b972755454252a383ba1007c665c928e8/reports/experiment_A_v2.2_full_coordinate.md)|0320f59b|13|38|[full_coordinate_quality](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/full_coordinate_quality.py)|—|
|[23](https://github.com/xiaoyunao/deep-proper-motion/blob/85e7040aa1e663b760f298b2bb1e5df8498d9cc6/reports/experiment_A_v2.3_faint_star.md)|85e7040a|7|16|[faint_closeout_v23](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/faint_closeout_v23.py)|—|
|[24](https://github.com/xiaoyunao/deep-proper-motion/blob/54c9ce5286b8b74797cf1bcc69c8b177fbcb0f26/reports/experiment_A_v2.4_full_footprint.md)|54c9ce52|8|134|[stripe82_comparison_v24](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/stripe82_comparison_v24.py)|—|
|[25](https://github.com/xiaoyunao/deep-proper-motion/blob/1171b9666b015b872d4e74bff92db23211e040fe/reports/experiment_A_v2.5_all_source.md)|1171b966|13|26|[incremental_motion_v25](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/incremental_motion_v25.py)|—|
|[26](https://github.com/xiaoyunao/deep-proper-motion/blob/7db7a8f216ec17397c4c6a791f8694bfd71ba4ba/reports/experiment_A_v2.6_color_completeness.md)|7db7a8f2|20|58|[mother_catalogue_v26](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/mother_catalogue_v26.py)|—|
|[27u](https://github.com/xiaoyunao/deep-proper-motion/blob/a2d030b4c6643c80c374a5aa879752f934f4db20/reports/experiment_A_v2.7_unified_main.md)|a2d030b4|7|59|[paired_solve_v27](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/paired_solve_v27.py)|—|
|[27p](https://github.com/xiaoyunao/deep-proper-motion/blob/b0ea1fc5f9ba93094310e4bc66386bb797c091de/reports/experiment_A_v2.7_integrated_production.md)|b0ea1fc5|14|59|[production_closure_v27](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/production_closure_v27.py)|—|
|[28](https://github.com/xiaoyunao/deep-proper-motion/blob/f4aaecac9132249feac98791d3d1bb8593521cc4/reports/experiment_A_v2.8_calibration_and_motion.md)|f4aaecac|8|22|[motion_science_v28](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/motion_science_v28.py)|8.16135|
|[29](https://github.com/xiaoyunao/deep-proper-motion/blob/bfb92a0c827652caf1e51438c5cbf3e9c85e9d49/reports/experiment_A_v2.9_chromatic.md)|bfb92a0c|8|30|[chromatic_verify_v29](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/chromatic_verify_v29.py)|4.05722|
|[210](https://github.com/xiaoyunao/deep-proper-motion/blob/145121a0be57be29a4c8d6152fa66ca17d75b8c1/reports/experiment_A_v2.10_chromatic_closure.md)|145121a0|7|25|[closure_diagnostics_v210](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/closure_diagnostics_v210.py)|1.20333|
|[211](https://github.com/xiaoyunao/deep-proper-motion/blob/7ba537d092a02711da6ef7eaeec86cfd84dcef5e/reports/experiment_A_v2.11_final_chromatic.md)|7ba537d0|9|26|[final_pairs_v211](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/final_pairs_v211.py)|0.49389|
|[212](https://github.com/xiaoyunao/deep-proper-motion/blob/80abbf53e37683db73ca93fe14db7f826db635a4/reports/experiment_A_v2.12_unified_calibration.md)|80abbf53|14|28|[unified_science_v212](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/unified_science_v212.py)|14.24028|
|[213](https://github.com/xiaoyunao/deep-proper-motion/blob/4c07bbc068874b83f38ca28c5f14f62d4e0df78d/reports/experiment_A_v2.13_stellar_calibration.md)|4c07bbc0|10|12|[stellar_compare_v213](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/stellar_compare_v213.py)|0.67389|
|[214](https://github.com/xiaoyunao/deep-proper-motion/blob/ae812f75edbce1a337197b778d38204a75545a50/reports/experiment_A_v2.14_calibration_frame_resolution.md)|ae812f75|8|13|[stellar_final_v214](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/stellar_final_v214.py)|1.50060|
|[215](https://github.com/xiaoyunao/deep-proper-motion/blob/7e271d30d5d4d7c63fbc2181a5188e4fa481a88b/reports/experiment_A_v2.15_network_response.md)|7e271d30|7|7|[stellar_control_v215](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/stellar_control_v215.py)|0.38839|
|[216](https://github.com/xiaoyunao/deep-proper-motion/blob/a22a9dc6b1ba117412e77c7ae76a6afd52924f5e/reports/experiment_A_v2.16_local_frame.md)|a22a9dc6|10|32|[stellar_final_v216](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/stellar_final_v216.py)|0.37799|
|[217](https://github.com/xiaoyunao/deep-proper-motion/blob/f7df2f6625f92441efd8c55c63557a63bcc8b8e5/reports/experiment_A_v2.17_anchored_local.md)|f7df2f66|8|23|[stellar_final_v217](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/stellar_final_v217.py)|0.12986|
|[218](https://github.com/xiaoyunao/deep-proper-motion/blob/bb3d50e131c617f23f1200b01a5543d3c0497acc/reports/experiment_A_v2.18_fixed_T.md)|bb3d50e1|7|30|[stellar_final_v218](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/stellar_final_v218.py)|0.10877|
|[219](https://github.com/xiaoyunao/deep-proper-motion/blob/1c1dd50dc06b78f436826d6b543d10ed8b5d4d2a/reports/experiment_A_v2.19_release_review.md)|1c1dd50d|8|31|[stellar_final_v219](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/stellar_final_v219.py)|0.08228|
|[220](https://github.com/xiaoyunao/deep-proper-motion/blob/38686b07ffc3470eec1ec2ef24d2550fcd2226e9/reports/experiment_A_v2.20_matched_calibration.md)|38686b07|7|12|[stellar_stats_v220](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/stellar_stats_v220.py)|0.03024|
|[221](https://github.com/xiaoyunao/deep-proper-motion/blob/b98916ad143075a9a09b543aa935f2dd0637de0c/reports/experiment_A_v2.21_main_solution.md)|b98916ad|6|33|[stellar_stats_v221](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/stellar_stats_v221.py)|0.02383|
|[222](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/reports/experiment_A_v2.22_final_choice.md)|8bb48aa4|11|37|[stellar_stats_v222](https://github.com/xiaoyunao/deep-proper-motion/blob/8bb48aa4a71e820b479e4abae1e9089134889d2c/src/deep_pm/stellar_stats_v222.py)|0.03252|

每行公开汇总按阶段前缀归类。续报与复核会共享阶段文件，不能相加。代表实现指向冻结树内的入口；精确还原旧运行时，先按报告指定的提交读取，改名和已移除的旧文件可用修订链中的 Git blob。可回接的账和失败记录见 cost_receipts。缺原账不代填。表内按当期计入，v2.12 为普通 0.541111 加条件 13.699167，两个分账仍独立保留，历史节点小时也不等于今天重算的报价。

### 复现层级

1. **小包独立复算。** 只读打包的旧报告数值、正式三方各配对结果、控制样本、运动机会、同步场输出与区间。以下冷读程序按原有效数字复算差值，独立核对全域分母、已发布 J 点值及终验场均差，重画同源双历元与多历元的径向 P68。默认只在内存出图。PNG 签名依赖本地字体，数字签名独立于渲染器。
2. **完整公开聚合。** 用 sources 里的版本和 SHA-256 取已有文件，解压 .gz 后校验。恢复具体修订可使用 `git cat-file blob <blob>`。建议在独立工作副本下运行旧表图脚本。代表命令为 `python3 scripts/v212-tables.py`、`PYTHONPATH=src python3 -m deep_pm.unified_figures_v212` 和 `python3 scripts/v222-tables.py`。无需查私有源。
3. **重做原始测量。** 如需核对旧成员、真实重抽、选择条件或未保留的派生量，先核验当时签名、科学角色、缓存和环境。只有报告留存的值限于当时记录，不把本索引当成完整的逐源可再生承诺。本轮不授权重拟合、重训或生产。

```bash
python3 scripts/v223-history.py verify
python3 scripts/v223-history.py verify --draw history-check.png --table history-check.tsv
```

显式写文件时路径须全新。使用独立副本时指定 `--pack` 和证据包文件名。台账的 `pct_change` 是有意义的规模和散布在原值为正时相对变化，`improvement_pct` 只对误差幅度定义。零点、符号斜率和方差份额的差保留原单位，不将有符号量换算为收益百分比。

在拥有两个冻结提交及完整 Git 历史的本地副本中运行 `python3 scripts/v223-history.py build` 可重建历史台账和压缩前的逻辑证据包。只更新本索引的公开文件，不提交或清理。验收结论以 v2.23 总报告为准，旧记录中的下一步建议、机时和授权均不向本阶段传递。
