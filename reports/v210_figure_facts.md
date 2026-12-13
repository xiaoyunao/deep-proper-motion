# v2.10 科学图与图注事实表

[科学结论](experiment_A_v2.10_chromatic_closure.md) · [可复算脚本](../src/deep_pm/closure_figures_v210.py) · [文件摘要与系数表](../results/summary/v210_facts.json) · [样本、误差与主表入口](../docs/closure_method_v210.md)

图名链接 PDF。东、北分别表示沿赤经大圆切向和赤纬方向的分量。位置残差单位 mas，自行单位 mas/yr。C0 为采用值，Trial 只用于独立确认。图面选择不更改主表。星等左闭右开。

## C1　位置与自行

[原生观测组一](../figures/v210_production/native_1.pdf) · [PNG](../figures/v210_production/native_1.png)　[原生观测组二](../figures/v210_production/native_2.pdf) · [PNG](../figures/v210_production/native_2.png)

从留出星系中按三列共同覆盖预选两块 2°×2° 天区，再从覆盖此处的 32 个来源块读取完整留出记录。每列取该仪器波段在窗口中有效测量最多的单个物理组。横坐标 RA 向右递减。灰线为 SDSS field 或 DECam CCD 的边界，标题为组内 TT MJD 中位数取整。由上而下为发布坐标、C0 和同步改动参考架的星系响应。每行用该行同源其他夜测量均值作参照，点为 1/16°×1/16° 内至少三次测量的北向中位残差，色标 ±100 mas。重复曝光不叠加，位置图不能解读为自行零点。

| 中心 RA, Dec (°) | 组 | MJD TT | 测量 / 格内测量 / 格 | 窗口内各阶段北向中位数 (mas) |
|---|---|---:|---:|---|
| 29, +1 | APO/r | 52971.2113 | 637 / 609 / 108 | -7.43 → +1.69 → +2.76 |
| 29, +1 | DECam/g | 58370.2785 | 2,588 / 2,330 / 445 | +5.24 → -2.21 → -2.96 |
| 29, +1 | DECam/r | 56933.3293 | 3,538 / 3,359 / 538 | -1.82 → +0.96 → +1.13 |
| 41, -1 | APO/r | 51075.4119 | 552 / 512 / 99 | -6.23 → -6.27 → -4.86 |
| 41, -1 | DECam/g | 58453.1565 | 3,152 / 2,824 / 532 | +3.59 → +0.28 → +0.66 |
| 41, -1 | DECam/r | 58067.2220 | 3,426 / 3,130 / 573 | +4.03 → +0.21 → +0.67 |

自行图使用 HEALPix RING，Mollweide 全天投影以 RA 270° 为中心，赤经向右递减。紫线是银河面。空白表示缺测或支持不足，零点为绿色，延伸色条表示超界。中位数 ±4，NMAD 0–16。NMAD 为偏离中位数的绝对值中位数乘 1.4826。每像素至少 30 个对象和 5 个不同主导组。以各轴偏离中位数的符号在组内求和得 \(s_g\)，中位数不确定度代理为 \(1.25331\,\mathrm{NMAD}\sqrt{\max(N,\sum_g s_g^2)}/N\)。通常两轴都要求 ≤2。组可相关，这项检查不足以认证绝对零点。

| 采用解的空间分布 | 入图支持 |
|---|---|
| [联合光谱 QSO](../figures/v210_production/joint_sky.pdf) · [PNG](../figures/v210_production/joint_sky.png) | 扫描内联合解含双历元，主表 r=21–23.5。1,490,693 个候选中 1,436,775 个落入 13,765 个 NSIDE 64 格。 |
| [QSO 局部](../figures/v210_production/joint_zoom.pdf) · [PNG](../figures/v210_production/joint_zoom.png) | NSIDE 128 有效格最多的 20°×15° 窗口。RA 20–40°、Dec −15–0°，456 格，16,127 个。 |
| [留出星系](../figures/v210_production/galaxies_sky.pdf) · [PNG](../figures/v210_production/galaxies_sky.png) | 扫描内联合解，与单一留出身份对应且未用作校准，不另切星等。13,509,189 个中 13,299,463 个落入 15,273 个 NSIDE 64 格。 |
| [星系局部](../figures/v210_production/galaxies_zoom.pdf) · [PNG](../figures/v210_production/galaxies_zoom.png) | 相同选窗规则，RA 120–140°、Dec 0–15°，NSIDE 128，1,367 格，381,511 个。 |
| [共同 QSO 二维 P68 改善](../figures/v210_production/pair_improvement.pdf) · [PNG](../figures/v210_production/pair_improvement.png) | 主表 r=21–23.5。左为扫描内联合与 Xiao 地基行，1,414,919 个中 1,392,162 个，14,059 格。右为登记足迹各模式与 NSC DR2，1,758,486 个中 1,240,819 个，9,635 格。 |
| [配对确认区](../figures/v210_production/confirmation_sky.pdf) · [PNG](../figures/v210_production/confirmation_sky.png) | 新光谱 QSO 的参考 r=21–23.5，扫描内联合解 62,115 个。C0 和 Trial 共用 NSIDE 64 掩膜，193 格，11,468 个，主导组按 SDSS run。升至 128 后仅 37 格。此图只反映有支持的确认区。 |

改善图的同格双方均须有数据，四个分量的不确定度代理 ≤4。NSIDE 64。以零运动为原点的模长第 68 分位计算 \(100(1-P_{68,\mathrm{ours}}/P_{68,\mathrm{ref}})\)。各面板分别配对，各自独立色条 ±50%、±80%。蓝色改善，红色变差。全天支持点、放大图和分层偏差场的权重不同。

[QSO 图数据](../results/summary/v210_qmaps.json.gz) · [星系图数据](../results/summary/v210_gmaps.json.gz) · [原生图数据](../results/summary/v210_native.json) · [配对图数据](../results/summary/v210_panels.json)

## C2　恒星自行差

外部 r=21–23.5。左、右分别为东、北。上排 x 为本工作，y 为外部值，等尺度 ±120，虚线 y=x。下排为本工作减外部，±27，高度比 0.225。横纵分箱均为 1 mas/yr，计数对数色阶 1–800。每个有至少 30 颗星的横轴箱按完整纵向分布求中位数和 NMAD，每四个有效箱显示一组红三角与黑误差棒。下列窗外计数为任一坐标超出相应正方形。HLC 与本工作共享 SDSS 资料，GPS1+ 也使用 SDSS，另有天测框架的相关性。差值分布同时包含双方测量误差及其相关项。

| 外部目录 | N | ±45 窗外 E / N | ±120 窗外 E / N | 全样本差值 16、50、84 分位，E / N |
|---|---:|---|---|---|
| [Stripe 82 HLC](../figures/v210_production/hlc.pdf) · [PNG](../figures/v210_production/hlc.png) |335,880|2,454 / 2,622（0.731 / 0.781%）|30 / 27（0.009 / 0.008%）|−10.23, −1.04, 8.11 / −7.72, 1.02, 9.86|
| [GPS1+](../figures/v210_production/gps1_plus.pdf) · [PNG](../figures/v210_production/gps1_plus.png) |159,580|18,774 / 19,241（11.76 / 12.06%）|1,672 / 1,776（1.05 / 1.11%）|−20.10, 0.02, 19.81 / −19.53, 0.36, 20.76|

[完整差值分位数与二维计数](../results/summary/v210_stars.json.gz)

## C3　单次测量的星等趋势

[留出星系星等残差](../figures/v210_production/galaxy_magnitude.pdf) · [PNG](../figures/v210_production/galaxy_magnitude.png) · [冻结直方图](../results/summary/v28_held_residual_density.json)

7.2×2.03 英寸。历史留出参考星系以 SDSS 16–22、NSC 各次本波段 15–23 入选。主表使用源级观测 r<23.5 并保留未知 r。SDSS TYPE=3 为延展、6 为星，NSC CLASS_STAR 为分类评分。沿用历史分组，仅在物理组与原形态层内至少 8 个独立星系时减去天顶残差中位数，旧形态层不作点源纯度解释。显示窗为 16–24、±180 mas，每格 0.2 mag × 4 mas，至少 30 次的星等箱按完整纵向分布给出第 16、50、84 分位。

| 组 | 星系 | 物理组 | 测量 | 入窗 | 窗外 |
|---|---:|---:|---:|---:|---:|
| APO r |4,183|295|8,877|8,122|755|
| DECam g |2,857|457|6,955|6,661|294|
| DECam r |4,485|767|13,608|13,222|386|
| DECam i |2,568|629|11,426|11,043|383|

## C4　颜色与星等响应

取有适用颜色、观测几何和跨夜支持的独立 QSO 测量。位置诊断不限定光谱 r=21–23.5。APO r、DECam u、g、r 依次有 175,899、7,703、354,106、358,267 次，至少十次的物理组数分别为 2,391、182、4,995、4,977。C0 与试验对应同一组测量。源 r 优先 NSC MAG_AUTO，回退 SDSS modelMag。颜色从 SDSS PSF 测量推断，APO r 用 r−i 减 0.3，其他列用 g−i 减 0.7。

- [颜色与亮度](../figures/v210_production/colour_magnitude.pdf) · [PNG](../figures/v210_production/colour_magnitude.png)。横轴为收缩后的相对颜色，纵轴为源 r，展示 18–23.5。格宽 0.125×0.25 mag，每格至少 20 次，天顶残差中位数 ±60 mas。
- [天顶与正交响应](../figures/v210_production/directions.pdf) · [PNG](../figures/v210_production/directions.png)。按相对颜色乘 tan z 每 0.2 mag 分箱，至少 30 次且 5 个观测夜，取夜中位数的中位数。正交方向为天顶单位向量在东、北平面逆时针旋转 90°。
- [条件趋势](../figures/v210_production/partial_response.pdf) · [PNG](../figures/v210_production/partial_response.png)。同组至少 3 个源，扣除其他预测量后的颜色和 r 与北向残差。先把单次分量限制到 ±600 mas，再按组去均值。每箱至少 50 次、8 个 run 或台址夜。曲线为单位中位数的中位数，试验阴影为 200 次重抽样的第 16–84 分位。[条件响应](../results/summary/v210_diagnostics.json)
- [最终配对自行变化](../figures/v210_production/paired_change.pdf) · [PNG](../figures/v210_production/paired_change.png)。扫描内 62,115 个终验对象中 62,009 个有观测 g−i。横轴为未收缩颜色，纵轴为试验减 C0，显示 −1 至 3 mag、±3 mas/yr。东、北入窗分别为 61,725、58,492。格宽 0.05 mag × 0.05 mas/yr，每两个合格箱示中位数与 NMAD，趋势用完整纵向样本。
