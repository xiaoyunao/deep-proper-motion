# 多历元自行论文图

科学数据采用冻结 v2.4 目录 `54c9ce5`。图按 Xiao et al. (2025) 的 Fig. 2、6、8、10 实际外观重新排版。全天图以 RA=270° 居中，赤经向右递减，紫线表示银河平面。目录分母、分箱和色限见[图件清单](../figures/v25/v25_paper_manifest.json)，二维计数见[公开聚合](../results/summary/v25_paper_frozen_summary.json.gz)。

**图 1　源密度与时间基线。** 上、下分别为每个 1° 天球格内的已归属源数除以原生共同参考及时间面积、联合时基中位数。源数分母为完整目录 85,860,706 条，上图有 85,860,427 条落入正面积格。点代表统计格心。时间颜色由短时基的红向长时基的蓝变化。[PDF](../figures/v25/P1_density_baseline.pdf) · [PNG](../figures/v25/P1_density_baseline.png)

**图 2a　QSO 自行随光谱 r 的分布。** 样本含 631,765 个三路严格共同 QSO。左右分别为赤经和赤纬自行，颜色表示二维分箱计数。分箱红三角为中位数，黑条为 NMAD；下方窄图展示两项统计对星等的依赖。二维图截取纵轴范围，分箱趋势使用完整自行值。[PDF](../figures/v25/P2a_qso_density.pdf) · [PNG](../figures/v25/P2a_qso_density.png)

**图 2b　同源 QSO 的精度和尾部。** 左列为相对零的二维自行模第 68 百分位，右列为自行模超过 20 mas/yr 的比例。每档采用相同光谱 QSO，少于 20 个共同源的档位不画趋势。21–22、22–23 等共有 402,722、62,190 个共同 QSO。[PDF](../figures/v25/P2b_qso_precision.pdf) · [PNG](../figures/v25/P2b_qso_precision.png)

**图 3a　QSO 自行零点。** 每个点为 HEALPix NSIDE=32、RING 像素内的中位自行，门槛为至少 30 个共同 QSO。左右为 21–22、22–23 等，上下为东、北自行。两档有 3,245 和 716 个像素通过门槛，含 394,038 和 36,229 个共同 QSO。采用 −5 至 +5 mas/yr 的相同色限。[PDF](../figures/v25/P3a_qso_zero.pdf) · [PNG](../figures/v25/P3a_qso_zero.png)

**图 3b　相对 Xiao2025 与 NSC DR2 的自行改善。** 取与图 3a 相同的像素和成对对象。颜色为 100 × (1 − 新目录 P68 / 参照目录 P68)。蓝色表示 P68 降低，红色表示升高。上排相对 Xiao 的独立色限为 ±50%，下排相对 NSC 为 ±90%，同一排两星等档共用色限。有限值越界按色条端点显示，统计使用原值。[PDF](../figures/v25/P3b_qso_gain.pdf) · [PNG](../figures/v25/P3b_qso_gain.png)

**图 3c　独立留出星系的自行零点。** 使用 40 个元数据选定核心中 29,821 个留出参考星系的自由自行。50 个 HEALPix NSIDE=16、RING 像素各有至少 30 个对象，合计 29,731 个星系，东西与南北面板采用共同的 ±5 mas/yr 范围。与图 3a QSO 的取样与像素尺度各自独立。 [PDF](../figures/v25/P3c_held_galaxy_zero.pdf) · [PNG](../figures/v25/P3c_held_galaxy_zero.png)

**图 4a　Stripe 82 恒星同源自行。** 四路严格共同 356,164 颗 HLC 恒星。横轴为本工作，纵轴上排为 HLC，自行分量左右分别为东、北。下排为本工作减 HLC。颜色为二维格内计数，红三角为中位数、黑条为 NMAD。两目录可共享部分 SDSS 扫描，差值受交叉协方差影响。[PDF](../figures/v25/P4a_s82_motion.pdf) · [PNG](../figures/v25/P4a_s82_motion.png)

**图 4b　Stripe 82 的恢复率与外部差值。** 横轴是 HLC clipped PSF r。左图在四路共同星上计算相对 HLC 的二维自行差值 P68，右图用同一个满足实际观测机会的 HLC 母样本作分母，各目录独立计数。22–22.5、22.5–23 等有 42,441、8,204 个母样本和 30,487、3,637 个四路共同对象。本目录在最暗一档的二维差值散布较小，同时恢复率只有 48.38%。[PDF](../figures/v25/P4b_s82_depth.pdf) · [PNG](../figures/v25/P4b_s82_depth.png)

**图 6　DECam g 色差的投影位置残差。** 两面板来自两个不共享曝光的切分，分别有 202、177 次曝光及 59,045、48,233 个有效测量项。对每条测量，将物理 DCR 预测量残差化，消去各源位置和自行；横轴为二维精度归一后的预测向量长度，纵轴为在该方向上的归一残差。共用对数计数色条。黑线斜率为 −22.10、−23.55 mas 每单位颜色乘 tan(z)，阴影为固定参考与样本下的曝光重权敏感区间。密度绘图截去 258、279 个横轴超界测量项，模型保持完整分母。 [PDF](../figures/v25/P6_dcr_projected_residual.pdf) · [PNG](../figures/v25/P6_dcr_projected_residual.png) · [清单](../figures/v25/v25_dcr_figure_manifest.json)

<details>
<summary>暂停方向的历史图件</summary>

**图 5　真实 Gaia DR4 小区互补。** 八个预选圈内，20–21、21–22、22–23 等分别有 1,050、975、266 个已推荐地基源。三条曲线采用同一分母，依次要求 Gaia 主表对应、有限自行、可靠六参数自行。误差条为按对象计数的 95% Wilson 区间。同一天区的相关性和全足迹选择未包含在区间内。[PDF](../figures/v25/P5_gaia_dr4_complement.pdf) · [PNG](../figures/v25/P5_gaia_dr4_complement.png) · [图件清单](../figures/v25/v25_gaia_figure_manifest.json)

</details>

[Xiao et al. (2025) 原论文及科学图](https://arxiv.org/html/2405.04016v2)
