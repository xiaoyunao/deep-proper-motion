# v2.12　图件及统计口径

[科学结论](experiment_A_v2.12_unified_calibration.md) · [数值表](v212_science_tables.md) · [逐带响应](v212_terms.md) · [生成程序](../src/deep_pm/unified_figures_v212.py)

所有 J 图来自正式参考架或其生产状态。C0 仅作配对对照。图中东、北为标准 μα*、μδ 方向，位置残差为 mas，自行为 mas/yr。分箱中位用所有有效纵坐标计算，至少 30 个对象或测量，密度图只显示图窗内的点。中位箱宽为密度箱宽的两倍。方向与颜色趋势图的误差棒为 1.2533 NMAD / √N 的描述性近似，有共享组和多次测量时不能替代按物理组重权的区间。自行精度图和暗星对照的误差棒为 NMAD 本身。

## 天顶和正交响应

横轴 (g−i−0.7) tan z，未去消光。DECam g、r、z 从左到右，天顶和正交从上到下。背景为 J 每 0.1 mag × 4 mas 测量次数，对数色条。中位点分别为 C0 和 J，每 0.2 mag。QSO 与留出星系相对其他夜，亮星用 DR3 传播位置。表内为三带各自可用于斜率的测量数，按源和夜的分母另见逐带响应。图上沿横轴分箱的趋势与控制观测组后估计的斜率不能直接互换。

|图件|g|r|z|
|---|---:|---:|---:|
|[光谱 QSO](../figures/v212_production/qso_directions.pdf) · [PNG](../figures/v212_production/qso_directions.png)|506,277|482,274|688,099|
|[留出星系](../figures/v212_production/galaxy_directions.pdf) · [PNG](../figures/v212_production/galaxy_directions.png)|65,979|100,915|106,711|
|[DR3 亮星](../figures/v212_production/star_directions.pdf) · [PNG](../figures/v212_production/star_directions.png)|22,906|24,495|26,813|

## 主表与外部恒星

|图件|样本与定义|
|---|---|
|[QSO 条件趋势](../figures/v212_production/qso_colour_magnitude.pdf) · [PNG](../figures/v212_production/qso_colour_magnitude.png)|扫描交集内实际联合多历元，观测 r=20–23.5。星等轴 2,022,265 个，颜色非空 2,018,662 个。横轴中位间隔 0.25 mag。图窗 ±8，颜色轴限制在 −1 至 4。|
|[QSO 分布](../figures/v212_production/qso_precision.pdf) · [PNG](../figures/v212_production/qso_precision.png)|同一星等样本，±40。每 0.05 mag × 1 mas/yr 计数，每 0.10 mag 给出中位与散布。|
|[方差构成](../figures/v212_production/motion_variance_by_mode.pdf) · [PNG](../figures/v212_production/motion_variance_by_mode.png)|交集内按身份哈希 1/128 样本，r=18–23.5，各 1 mag，末箱半等。各轴各项独立取中位。仅显示原生两巡天、底噪及参考项，其余项和有符号协方差见[方差表](../results/summary/v212_variance.json)。|
|[S82 HLC](../figures/v212_production/hlc.pdf) · [PNG](../figures/v212_production/hlc.png) 和 [GPS1+](../figures/v212_production/gps1_plus.pdf) · [PNG](../figures/v212_production/gps1_plus.png)|外部 r=21–23.5，主区真实联合 335,380 / 152,258 个。上排为本表对外部，±120，等比例。下排为本表减外部，±27。每 1×1 计数，2 mas/yr 中位箱，每四个有效箱显示一次。|

## 空间结构

赤经 270° 居中向右递减，紫色为银河面。HEALPix NSIDE=64，全图用等积投影。每像素至少 30 个源和 5 个主导物理组，符号分组估计的中位不确定度代理逐轴 ≤2 mas/yr，改善图放至 4。白区表示统计不足或无覆盖。局部图使用 NSIDE=128，在 20°×15° 网格上按有支持的格数最多选取，赤经 120°–140°、赤纬 0°–15°。不以改善或偏移幅度选区。

|图件|范围和分母|
|---|---|
|[联合光谱 QSO](../figures/v212_production/joint_sky.pdf) · [PNG](../figures/v212_production/joint_sky.png) · [局部](../figures/v212_production/joint_zoom.pdf)|主区两巡天联合，不限星等。上排两轴中位，下排 NMAD。2,353,364 个对象中 2,303,926 个进入 14,116 格。局部 1,083 格、46,822 个。|
|[留出星系](../figures/v212_production/galaxies_sky.pdf) · [PNG](../figures/v212_production/galaxies_sky.png) · [局部](../figures/v212_production/galaxies_zoom.pdf)|主区联合、无训练成员且仅一个留出身份。13,509,188 个中 13,301,081 个进入 15,274 格。局部 1,366 格、381,197 个。|
|[同源零点前后](../figures/v212_production/qso_sky_change.pdf) · [PNG](../figures/v212_production/qso_sky_change.png)|主区联合多历元 QSO，r=20–23.5。同一批配对源按 J 位置分格。C0 上、J 下，东左北右，统一 ±4。13,931 格、1,965,009 个。|
|[同源 P68 改善](../figures/v212_production/joint_improvement.pdf) · [PNG](../figures/v212_production/joint_improvement.png)|主表 r=21–23.5。主区多历元联合对 Xiao2025、登记区联合对 NSC、登记区仅 NSC 对 NSC。分别 13,993 / 8,921 / 1,235 格，1,366,040 / 970,939 / 80,242 个。100 × (1−J P68/对照 P68)，蓝为改善，红为恶化，独立色条 ±50 / 80 / 80%。|

这些全表图没有另开试验样本。历史高自行恢复与 GPS1+ 条件尺度机制图保持原版本，不用于表示更新后的绝对自行。
