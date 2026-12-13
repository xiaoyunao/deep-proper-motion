# v2.11　论文图件与图注事实

[结论](experiment_A_v2.11_final_chromatic.md) · [比较数值](v211_science_tables.md) · [分解](v211_terms.md) · [图件代码](../src/deep_pm/final_figures_v211.py)

所有新图提供同名 PDF 和 PNG。C0 为签发结果，Trial 为锁定的 DECam g/r/z 试验。E、N 为标准东、北分量。天测残差用 mas，自行用 mas/yr。星等左闭右开。NMAD 是偏离中位数的绝对值中位数乘 1.4826。趋势从逐行缓存重算；二维图像的分辨率不随统计箱合并。误差棒表示散布，不代表中位数标准误。

## 正式目录

| PDF 与预览 | 数据范围和图形定义 |
|---|---|
| [联合多历元 QSO](../figures/v211_production/qso_precision.pdf) · [PNG](../figures/v211_production/qso_precision.png) | 扫描内，主表 r=20–23.5，2,022,264 个。0.05 mag × 1 mas/yr 密度，1–5,000 对数，纵轴 ±40。每 0.10 mag 从全部有限值算中位 ±NMAD，N≥30。 |
| [分模式改善](../figures/v211_production/joint_improvement.pdf) · [PNG](../figures/v211_production/joint_improvement.png) | 主表 r=21–23.5。自上而下为共同天区多历元联合解对 Xiao2025、登记区联合解对 NSC、登记区仅 NSC 对 NSC。分别 13,991/8,918/1,213 格，1,365,906/970,774/78,892 个入图对象。100×(1−本表 P68/外表 P68)，正值蓝，负值红，各自色条 ±50/80/80%。 |
| [分模式条件方差](../figures/v211_production/motion_variance_by_mode.pdf) · [PNG](../figures/v211_production/motion_variance_by_mode.png) | 已合并修订、排除旧身份，重新读 32 个窄分片与修订表。18–23.5 等按整星等，末箱 23–23.5。各项份额单独近似中位，N≥30，不保证相加为一。 |
| [S82 HLC](../figures/v211_production/hlc.pdf) · [PNG](../figures/v211_production/hlc.png) 和 [GPS1+](../figures/v211_production/gps1_plus.pdf) · [PNG](../figures/v211_production/gps1_plus.png) | 外部 r=21–23.5 且主区真实联合，335,380 / 152,258。上排横本表纵外部，1:1 正方形 ±120，下排本表减外部 ±27，高度比 0.225。每 1×1 密度 1–800 对数。2 mas/yr 统计箱 N≥30，每四个有效箱显示一次中位及 NMAD，纵向超界值仍计入。 |
| [GPS1+ 输入组成](../figures/v211_production/gps_inputs.pdf) · [PNG](../figures/v211_production/gps_inputs.png) | 主区联合，横向 ±20。PS1-only 66,068，含 SDSS 无 Gaia 67,921，含两者 17,431，全体包括另 838 个。每 2 mas/yr 箱显示外部条件中位，未以斜率校正。 |

[正式 QSO 天区](../figures/v210_production/joint_sky.pdf) · [局部](../figures/v210_production/joint_zoom.pdf) · [留出星系天区](../figures/v210_production/galaxies_sky.pdf) · [局部](../figures/v210_production/galaxies_zoom.pdf)。复用已核对未变的 C0 总体。主区联合 QSO 1,490,693 个中 1,436,775 个入图，留出星系 13,509,189 个中 13,299,463 个入图。NSIDE 64/128。空间支持依据[原统计说明](v210_figure_facts.md)，各格要求至少 30 个对象、5 个主导组，按符号组和估计的轴中位不确定度代理不超过 2，分模式改善图两表各轴不超过 4。所有全天图 RA 270° 居中向右递减，紫色银河面。空白表示没有足够支持。保留[时间和覆盖](../figures/v29_production/finite_motion_baseline.pdf)、[高自行轨迹](../figures/v29_production/ground_motion_trajectories.pdf)和[留出恢复](../figures/v29_production/held_ground_motion_recovery.pdf)及[原分母](v29_figure_facts.md)。高自行恢复为预设范围内的计数比及 Wilson 区间。

## 校准机制与配对试验

| PDF 与预览 | 定义 |
|---|---|
| [Fig 3](../figures/v211_production/galaxy_magnitude.pdf) · [PNG](../figures/v211_production/galaxy_magnitude.png) | 按同组同形态至少 8 个不同留出星系扣天顶方向中位。APO r、DECam g/r/i 分别 8,877/6,955/13,608/11,426 次。密度 0.2 mag × 4 mas，±180。每 0.4 mag 画 16/50/84 分位，N≥30。 |
| [颜色与亮度](../figures/v211_production/colour_magnitude.pdf) · [PNG](../figures/v211_production/colour_magnitude.png) | 同一批确认 QSO，APO r、DECam g/r/z 依次 152,651/308,077/299,461/253,807 次有跨夜比较的受支持位置。网格 0.125 × 0.25 mag，N≥20，天顶中位 ±60。 |
| [天顶与正交](../figures/v211_production/directions.pdf) · [PNG](../figures/v211_production/directions.png) | 颜色差乘 tan z，每 0.4 mag，至少 30 次和 5 个独立单位，先求各夜中位再取夜间中位。正式条件斜率另见系数表。 |
| [控制其他变量后](../figures/v211_production/partial_response.pdf) · [PNG](../figures/v211_production/partial_response.png) | 同组中心化并投影掉其他解释变量，横轴分别每 0.5 和 0.8 mag。每箱至少 50 次和 8 个单位，阴影是 Trial 的 200 次 run/夜抽样 16–84 分位。 |
| [配对 PM 变化](../figures/v211_production/paired_change.pdf) · [PNG](../figures/v211_production/paired_change.png) | 光谱参考 r=21–23.5 的 87,565 个联合 QSO 中 87,429 个有观测颜色者。每 0.05 mag × 0.05 mas/yr 密度，每 0.10 mag 计算中位和 NMAD，N≥30，显示间隔两个有效箱。 |
| [配对 PM 空间图](../figures/v211_production/confirmation_sky.pdf) · [PNG](../figures/v211_production/confirmation_sky.png) | 以主导 SDSS run 为组。两边共用 NSIDE 64 掩膜，290 格、17,065 个，轴中位 ±4，NMAD 0–16。零点为绿色。只代表有足够支持的确认区。 |

原生单次位置图按真实 run×camcol 或 NSC exposure 分列。由发布位置到 C0 再到核心试验，均减去该版本同源其他夜位置均值。灰线为 SDSS field 或 DECam CCD 边界，每 1/16° 格至少三次测量，色限 ±100 mas。单物理组内部空间结构不作独立零点认证。沿用只按覆盖选定的窗口，重新读 32 个来源块。

- 29°、+1° [东](../figures/v211_production/native_1_east.pdf) · [北](../figures/v211_production/native_1.pdf)。APO r、DECam g/r 各有 637/2,588/3,538 次测量，108/445/538 格。
- 41°、−1° [东](../figures/v211_production/native_2_east.pdf) · [北](../figures/v211_production/native_2.pdf)。对应 552/3,152/3,426 次测量，99/532/573 格。
