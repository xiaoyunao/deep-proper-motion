# 形态中性的全源样本与暗端测量

## 科学基线

v2.4 的联合多历元目录包含 85,860,706 个唯一推荐解，在 12,411.59 deg² 实际产出。严格同源 QSO 的二维自行 P68 相对 Xiao2025 在 21–22、22–23 等改善 12.2%、23.7%。同一数据下，全 NSC 波段比 physical-r 多 27,486,097 条分块合格解。该快照固定为 `54c9ce5`。[基线科学报告](experiment_A_v2.4_full_footprint.md)

早期源数差额同时包含天区、星等、旧目录的 Gaia 匹配政策和测量质量。用同一原生支持掩膜比较两份目录，再用真实 SDSS 物理测量和 NSC 别名核对共同身份。当前 96 块已完成的小样本中有 4,250,825 条形态筛选前的 NSC 归属矩形内别名，其中 2,767,741 条自身拥有有限发布 PM。别名可对应拆分或合并，后续唯一物理源数以成员核对为准。[先导计数](../results/summary/v25_nsc_alias_pilot96_summary.json)

18,110 个注册核心的 NSC 库存已全部读取。四个互斥来源范围共读入 1,140,393,581 条发布表记录，含缓存缓冲区。按每个发布位置的半开归属矩形取回 909,344,314 条对象别名，其中 579,119,129 条有有限的官方 NSC 自行与误差。接下来以原生几何、跨边界别名和真实测量成员为三项条件收口。这个数量描述的是输入母表规模，包含远暗于科学样本的对象，并保留位置与身份可能存在歧义的来源。[范围一](../results/summary/v25_nsc_alias_0-4528_summary.json) · [范围二](../results/summary/v25_nsc_alias_4528-9056_summary.json) · [范围三](../results/summary/v25_nsc_alias_9056-13584_summary.json) · [范围四](../results/summary/v25_nsc_alias_13584-18110_summary.json)

## 同一实际足迹的目录规模

在相同 0.025° 原生参考与时间支持掩膜内，Xiao 文件有 **262,548,338** 行，其中 **219,050,757** 行为地基 `PM_SOURCE=DESI`，43,497,581 行为 `Gaia`。本目录有 **85,209,477** 个已归属推荐源落在同一掩膜。全目录 85,860,706 的计数另保留靠近支持边界、与采样网格归属不同的源。

Xiao 的地基行中，DESI PSF 类型有 **62,397,770**，其余 **156,652,987（71.5%）** 分为 DEV、EXP、REX、SER。这量化了旧目录覆盖大量非 PSF 样本的事实。当前的 NSC 形态指标与 DESI 类型不是同一个测量，逐对象差额还受跨目录身份、实际检测、星等来源与原质量入口影响。

| 观测 r 档 | Xiao 地基行 | Xiao 的 Gaia 行 | 本目录推荐源 |
|---|---:|---:|---:|
| <20 | 16,449,848 | 32,213,284 | 36,579,969 |
| 20-21 | 33,256,583 | 10,575,830 | 18,048,162 |
| 21-22 | 79,868,861 | 704,044 | 22,249,324 |
| 22-23 | 80,157,181 | 4,422 | 8,292,709 |
| >=23 | 9,318,284 | 1 | 39,313 |

Xiao 各档使用 DESI r，本目录使用 NSC 或 SDSS 的观测 r。表内是同足迹边际数量。共同 r 的差额与退出归因由物理测量身份链接限定。[同足迹计数和计算回执](../results/summary/v25_footprint_counts_summary.json)

## Stripe 82 的暗端分母与精度

最暗档 22.5–23 等有 8,204 颗固定机会恒星，原目录恢复率 48.38%，Xiao 地基为 92.52%。四路共同 3,637 颗恒星的二维 HLC 差值 P68 为本目录 20.64、Xiao 22.65、NSC 22.58 mas/yr。配对反映重复扫描条件，两侧共享部分 SDSS 测量。恢复率与同源精度应同时报告。[HLC 固定分母](../results/summary/v24_stripe82_comparison_summary.json.gz)

## 留出星系自由自行与颜色项

40 个预选核心给出 29,821 个独立留出星系的自由自行。东、北中位值为 +0.18、+0.12 mas/yr，二维自行模的 P68 为 9.71 mas/yr。两轴 NMAD 分别为 5.81、5.83 mas/yr。窗口试验覆盖与全域光谱 QSO 不同，星系与 QSO 的零点差只作为进一步匹配观测条件的依据。

以 SDSS 观测 g−i 构造对 DECam g 的投影天顶效应，在两组互不共享 DECam g 曝光的留出对象上得到相同符号。202、177 次独立曝光分别给出条件斜率 −22.10、−23.55 mas 每单位颜色乘 tan(z)。该估计在固定原参考零点的情况下对位置与运动子空间残差化，后续需在相同测量、共同星系和恒星身份下联合估计组零点与系数。两组证据已达到进入一次受限 M0/M1 对照的门槛。[留出星系统计](../results/summary/v25_held_galaxy_summary.json)

## 论文图

已从一次计算节点读出制作两轴真实密度、Stripe 82 自行与残差、天空源密度与时基、QSO 零点和同口径改善。所有图配有 PDF 和 300 dpi PNG。[论文图与完整图注](v25_paper_figures.md) · [方法和增量预算](../docs/running_v25.md)

<details>
<summary>已完成的 Gaia DR4 先导记录，本阶段暂停该方向</summary>

## Gaia DR4 的真实对照

ESA 的 `gaiadr4.gaia_source` 已可查询。八个按几何选定的半径 0.2° 圈用于先导，以两年的 ICRS 自行将地基源传播至 Gaia J2017.5。采用双向唯一匹配、0.3″ 邻源裕量。可靠 PM 需要正式六参数解、`unreliable_astrometry=false`、有限正定两轴 PM 协方差，且最大主轴标准误差 ≤1 mas/yr。0.7″ 和 1″ 的门槛在下表给出相同计数。[官方字段定义](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html)

| 地基观测 r | 地基推荐源 | 主 DR4 表对应 | 有有限 DR4 PM | 有可靠 DR4 PM | 地基解超出该可靠 PM 口径 |
|---|---:|---:|---:|---:|---:|
| 20–21 | 1,050 | 1,004 | 999 | 890 | 160 |
| 21–22 | 975 | 370 | 278 | 83 | 892 |
| 22–23 | 266 | 5 | 2 | 0 | 266 |

八圈合计 4,549 个既有推荐解，实际结果只适用于这些圈和此质量定义。DR4 的补充表有不同的收录口径，全域结果还需一次相同的分区对照。跨目录比较保留 Gaia 的 G、BP−RP 和地基的观测 r、颜色定义。暗恒星的外部自行验证以 HLC 为主。[先导分区统计](../results/summary/v25_gaia_dr4_pilot_summary.json) · [ESA 批量数据说明](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_archive/sec_cu9arch_changes_compared_with_previous_version/ssec_cu9arch_bulk_download.html)

</details>
