# v2.9 科学图与事实表

[中文科学报告](experiment_A_v2.9_chromatic.md) · [数值与跨版变更](../results/summary/v29_science_changes.json) · [输入、PDF 和 PNG 哈希](../figures/v29_production/figure_sources.json)

共 22 幅，每幅均有 PDF 和 PNG。下列条目供论文作者引用。前 8 幅检验未采用的候选响应。后 14 幅来自唯一采用的 C0 主表及其验证数据。不要将试验后的值当作已发布的改正。自行单位 mas/yr，角位置残差单位 mas，星等区间左闭右开。东向自行含 cos δ。

## 逐历元标定及独立重拟合

[分面样本和色标](../results/summary/v29_panels.json) · [条件响应、组数与误差](../results/summary/v29_conditions.json) · [终验](../results/summary/v29_pm_endpoint.json)

| 图 | 读图口径 |
|---|---|
| [天顶及正交方向](../figures/v29_production/zenith_components.pdf) · [PNG](../figures/v29_production/zenith_components.png) | 独立 QSO。横轴为相对观测颜色乘 tan z，−1 至 1.5 mag。纵轴为相对其余夜均值的 C0 残差，±300。每格 1–300 次测量，对数色标。APO r、DECam g/r/i 分别涉及 690、1,241、1,265、1,102 个扫描或站点夜标签。每箱至少 30 条和 5 组，点为组中位数的中位数，误差为 199 次组抽样中央 68%。 |
| [APO r 颜色与亮度](../figures/v29_production/colour_magnitude_APO_r.pdf) · [PNG](../figures/v29_production/colour_magnitude_APO_r.png) | 观测 PSF r−i 减 0.3。留出星系、训练 QSO、终验 QSO、DR3 亮星依次为 52,430、742,956、449,778、24,797 次测量。 |
| [DECam g 颜色与亮度](../figures/v29_production/colour_magnitude_DECam_g.pdf) · [PNG](../figures/v29_production/colour_magnitude_DECam_g.png) | 观测 PSF g−i 减 0.7。四组依次为 65,979、1,170,427、715,835、22,944 次。 |
| [DECam r 颜色与亮度](../figures/v29_production/colour_magnitude_DECam_r.pdf) · [PNG](../figures/v29_production/colour_magnitude_DECam_r.png) | 同一颜色定义。四组依次为 100,915、1,197,600、731,253、24,533 次。 |
| [条件颜色趋势](../figures/v29_production/partial_colour.pdf) · [PNG](../figures/v29_production/partial_colour.png) | 物理观测组内对比，颜色显示 ±1.8 mag，东、北残差 ±30。控制亮度、几何和其他条件。 |
| [条件星等趋势](../figures/v29_production/partial_magnitude.pdf) · [PNG](../figures/v29_production/partial_magnitude.png) | 组内相对 r 显示 ±3 mag，东、北残差 ±30。控制颜色、几何和其他条件。 |
| [自行变化和独立收益](../figures/v29_production/motion_response.pdf) · [PNG](../figures/v29_production/motion_response.png) | 68,598 个有适用测量的终验 QSO，光谱 r 为 21–23.5。逐历元影响预测与两分量实际重拟合差、绝对分量减小量比较。各轴 ±4，密度 1–400。至少 30 源，三角为中位数，线段为第 16–84 分位。 |
| [固定构成的空间对照](../figures/v29_production/standardized_sky.pdf) · [PNG](../figures/v29_production/standardized_sky.png) | 65,904 个有支持的终验 QSO，21–23 等。按 r=22 和 g−i=0.7 分四格，采用同一总体占比加权格内中位数。RING NSIDE=8，每格至少 5 源、像素至少 30 源，245 个有效像素，色标 ±5。与 36 个天区对余区的条件匹配检验分开。 |

颜色—星等图的两行用相同测量，色标是天顶残差中位数 ±60。相对颜色 −1 至 1.75，r 为 15–23.5，二维格至少 20 次、边际趋势至少 30 次。亮星取 DR3 传播位置作对照，其余组取其他夜均值。条件图要求每个物理组至少三源，每个趋势箱至少 50 次测量、8 个独立单位。线为单位中位数的中位数，候选阴影为 200 次组重抽样的第 16–84 分位。历史 QSO 与星系之差 −7 至 +97 mas 指跨夜中位差分布的第 16–84 分位，不能标作 1σ。

## 采用主表、共同样本和外部检验

[全表分箱和趋势](../results/summary/v29_readback.json) · [恒星交叉误差](../results/summary/v29_external.json) · [高自行分母及区间](../results/summary/v29_native.json) · [轨迹选例](../results/summary/v29_archive_and_seasons.json)

天球图采用 Mollweide 投影，RA 270° 居中，向右递减，接缝 90°，紫色银河面。留出星系和 QSO 图用 RING NSIDE=16，每像素至少 30 个有限源和 5 个主导观测组。上排东、北中位数 ±5，下排 NMAD 0–12，未通过的像素留白。NMAD 取 1.4826 倍相对中位数的绝对偏差中位数。P68 取相对于零的二维模长第 68 分位，保留零点偏差。

| 图 | 读图口径 |
|---|---|
| [观测机会与时基](../figures/v29_production/finite_motion_baseline.pdf) · [PNG](../figures/v29_production/finite_motion_baseline.png) | 1° 网格，联合多历元支持面积占格面积 0–100%。右侧限上述占比大于零且至少 30 个有时基的有限解的格，画格内全部模式的近似中位时基，0–22 年。面积由观测几何积分。 |
| [留出星系](../figures/v29_production/held_galaxy_zero_scatter.pdf) · [PNG](../figures/v29_production/held_galaxy_zero_scatter.png) | 全足迹留出对象，合并星等，1,261 个有效像素。 |
| [QSO 21–22](../figures/v29_production/qso_zero_scatter_21_22.pdf) · [PNG](../figures/v29_production/qso_zero_scatter_21_22.png) | 主表观测 r，1,079 个有效像素。 |
| [QSO 22–22.5](../figures/v29_production/qso_zero_scatter_22_22p5.pdf) · [PNG](../figures/v29_production/qso_zero_scatter_22_22p5.png) | 同口径，1,040 个有效像素。 |
| [QSO 22.5–23](../figures/v29_production/qso_zero_scatter_22p5_23.pdf) · [PNG](../figures/v29_production/qso_zero_scatter_22p5_23.png) | 同口径，1,009 个有效像素。 |
| [QSO 23–23.5](../figures/v29_production/qso_zero_scatter_23_23p5.pdf) · [PNG](../figures/v29_production/qso_zero_scatter_23_23p5.png) | 同口径，750 个有效像素。 |
| [三目录同源改善](../figures/v29_production/qso_same_object_improvement.pdf) · [PNG](../figures/v29_production/qso_same_object_improvement.png) | 每像素三者均有解，Xiao 仅地基。RING NSIDE=32，N≥30，不另切组数。21–22、22–23、23–23.5 等分别 3,770、3,637、517 像素。色值 100×(1−P68主表/P68对照)，蓝为改善，红为退化。左右独立色标，Xiao2025 ±50%，NSC DR2 ±80%。 |
| [QSO 自行分布](../figures/v29_production/qso_magnitude_pm.pdf) · [PNG](../figures/v29_production/qso_magnitude_pm.png) | 2,728,875 个分量配对输入，显示 r 20–23.5、自行 ±40。下排为分量中位数及 NMAD。 |
| [S82 HLC 恒星](../figures/v29_production/hlc_pm.pdf) · [PNG](../figures/v29_production/hlc_pm.png) | 外部 r 为 21–23.5，匹配 335,880 颗。上排主表与外部，下排主表减外部。两轴 ±45。 |
| [GPS1+ 恒星](../figures/v29_production/gps1_plus_pm.pdf) · [PNG](../figures/v29_production/gps1_plus_pm.png) | 同口径，159,580 颗。两份恒星对照均存在测量共享，差值不等于主表独立误差。 |
| [恒星重现和残差](../figures/v29_production/stellar_recovery_residuals.pdf) · [PNG](../figures/v29_production/stellar_recovery_residuals.png) | 外部机会 N≥30，位置重现率和 Wilson 95% 区间。匹配至少 30 颗时给出分量中位差、径向差 P68。位置重现不保证运动一致。 |
| [自行方差分量](../figures/v29_production/motion_variance_by_mode.pdf) · [PNG](../figures/v29_production/motion_variance_by_mode.png) | 联合多历元、联合双历元、仅 NSC、仅 SDSS。18–23.5 半星等箱，N≥30。两分量各自列出发布测量、底噪和参考项的份额中位数，各线不能直接相加。 |
| [真实运动轨迹](../figures/v29_production/ground_motion_trajectories.pdf) · [PNG](../figures/v29_production/ground_motion_trajectories.png) | 五个按速度和成员哈希选取的实例。横轴 TT 儒略年，纵轴相对 J2015.5 的东、北偏移，单位角秒。单次棒为 W0 独立位置误差，线为地面运动拟合。 |
| [留出高自行恢复](../figures/v29_production/held_ground_motion_recovery.pdf) · [PNG](../figures/v29_production/held_ground_motion_recovery.png) | DR3 留出对象。按参考速度、G、地基时基和面密度分别比较两版可搜索分母和本版原生支持分母，Wilson 95% 区间。最高速度档仅 25 个可搜索对象。 |

三张 QSO 或恒星密度图以对数色标画真实计数，空箱留白。每个横坐标箱至少 30 颗，红三角为中位数，黑线为 ±NMAD。趋势计算保留纵轴显示范围外的尾部。最暗档全模式 P68 与联合多历元子集方向不同，引用时须同时注明星等定义和观测模式。
