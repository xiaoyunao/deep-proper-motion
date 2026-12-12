# 论文科学图长期规范：复刻 Xiao et al. (2025)

更新：2026-12-10。用户要求所有主要图直接参考其 2025 年论文，尤其带颜色散点的全天图。此规范用于后续全部论文图；优先于此前各阶段临时绘图风格。图形更新从冻结科学结果读取。

## 1. 直接参考

论文：https://arxiv.org/html/2405.04016v2

- Fig. 2 时间基线：https://arxiv.org/html/2405.04016v2/time_32.png
- Fig. 4 位置偏移：https://arxiv.org/html/2405.04016v2/position.png
- Fig. 6 星系零点：https://arxiv.org/html/2405.04016v2/galaxy_32_ra_mu.png 及 galaxy_32_dec_mu.png
- Fig. 8 QSO 分布：https://arxiv.org/html/2405.04016v2/quasar_mag_distribution_ra.svg 及 quasar_mag_distribution_dec.svg；颜色图用 quasar_color_distribution_ra.svg / dec.svg。
- Fig. 10 S82：https://arxiv.org/html/2405.04016v2/s82_offset_ra.png 及 s82_offset_dec.png

上述原图已经逐张视觉核对。以下区分“原图可见特征”和“本项目选定实现”；字体、marker 数值和 colormap API 名是复刻选择，不能声称恢复了原论文脚本。

## 2. 全天彩色散点图

### 几何、排版与颜色

- 原图中央经线 RA=270°，RA 向右递减，接缝 RA=90°。赤道从左至右标签为 60、30、0、330、300、270、240、210、180、150、120。
- 原图可见的水平纬线与纬度间距符合 Mollweide 式几何。用户口头所说的 Aitoff 图，以原图实际外观为准。本项目选定 Matplotlib projection='mollweide' 来复刻；若找回原作者脚本，采用原脚本并保持上述方向。
- RA 网格 30°，Dec 网格 15°（−75° 到 +75°）。白底、黑色细椭圆框、浅灰虚线格网。
- 紫色细线画银河面，带沿线旋转的 Galactic Plane 标签。由 b=0 的 Galactic 坐标转 ICRS；跨投影接缝时断线。
- 统计单元中心用实心小圆点 scatter，各点保持清楚的白色间隙。HEALPix 使用实际像素中心；已有 RA/Dec 方格使用实际格心。颜色只表示所标统计量，marker 大小固定。
- 保持原统计分辨率、像素编号、RING/NESTED 约定、支持门槛与缺测值。采用 alpha=1、无 marker 描边；点面积可从每个最终面板 2–4 pt² 试排一次后固定。原图 exact marker size 未知。
- 有限数值的零值正常着色；无支持天区留白。支持不足的天区由图注和单独的支持图表达。必要时使用很浅的空心标记，不铺大面积灰底。
- 色条在地图下方，横向、窄，长度约地图 80%–85%，带明确单位。范围外有限值用色条三角延伸表示；统计计算保留真实值。
- 复刻原图的零点色序采用 jet（负蓝、正红），初始共同范围 −5 到 +5 mas yr⁻¹。时间基线用 jet_r（短红、长蓝）；原图约 5–20 yr，新数据范围依据实际支持固定并记录。需要突出更小零点时，整组采用同一预定更窄范围并保留超范围标记。
- 同一指标、同一比较组的所有面板使用相同色限。收益明确为 100×[1−P68(new)/P68(reference)]：正收益蓝，退化红；保持方向一致。百分比与自行零点分别设量纲和色限。
- 地图中只保留简短面板标签、星等段和必要科学符号。面积、样本数、支持阈值与统计定义放图注。

统一坐标变换：

    center_ra_deg = 270.0
    lon = -np.deg2rad((ra_deg - center_ra_deg + 180.0) % 360.0 - 180.0)
    lat = np.deg2rad(dec_deg)
    tick_label_ra = (270.0 - projected_longitude_deg) % 360.0

### 需要保持的统计含义

- 空间统计点代表格内对象统计量，不代表逐个天体。
- 面密度分母为对应的真实支持面积；图上的圆点面积不用于计算覆盖。
- 在 HEALPix 中心直接 scatter，避免为绘图重采样成一层细密 pcolormesh。
- 更换画风与重算科学统计分开。只有缺少所需二维计数/残差分布时，才从既有冻结源表做一次只读聚合。
- 色限、bin、门槛、样本定义、各面板实际 N 和科学版本写入配套 manifest，正文图面保持简洁。

## 3. QSO 的星等、颜色与精度图：Fig. 8 模板

- 两个自行分量分别成列，主面板是 μ–r 或 μ–颜色的真实二维计数密度。
- 上覆红色实心三角分箱中位数，黑色竖条表示预先定义的分布离散度。
- 下方紧贴两个共享 x 的窄面板：中位数、散布。新工作散布优先使用已有 NMAD；图注定义清楚。
- 散布条与中位数不确定度分别命名。需要中位数误差时，用独立的细误差条/阴影并写明估计方法。
- 本项目选定 Spectral_r 复刻原图“低密度紫蓝、高密度红”的色序。色条标 N per bin；跨目录比较统一 bin 与归一化。依据动态范围选线性或 LogNorm，记录选择。
- 对照目录的 P68、尾部率和有效源恢复率安排成紧凑的科学比较面板；计数放图注或小条带。
- 已有方法没有拟合曲线时，保留分箱趋势。新增多项式需有科学模型和独立验证依据。
- 所有星等、颜色必须写明来源（光谱 r、HLC r、NSC 观测 r 各自命名），避免把不同定义拼成同一横轴。

## 4. S82 外部自行图：Fig. 10 模板

- 左右两列分别为 μα*、μδ。
- 每列上方大近正方形面板展示本工作与 HLC 的 PM–PM 二维密度，黑色 y=x 虚线。
- 下方紧贴窄残差面板，展示 Δμ–PM 二维密度，黑色 y=0 虚线。统一 Δμ=new−HLC 的符号。
- 复刻本工作 PM 为横轴、HLC PM 为纵轴；分箱中位数红三角、离散度黑色误差条。
- 另一张同组图展示随 HLC r 的偏差、散布与恢复率，母样本和共同样本同时保留。
- 横纵轴都有误差且可共享 SDSS 观测。仅为模仿外观而增加的普通最小二乘斜率没有精度解释；拟合需有明确的双侧误差模型。
- ΔP68 的图注写明“相对 HLC 的二维自行差值”，与新目录单独的固有误差分别表达。

## 5. 字体、输出与版式

以下为本项目选定实现：

- 单栏约 3.5 in、双栏约 7.2 in；按期刊最终印刷尺寸核查。
- 黑字、白底、衬线字体。优先 Times New Roman，fallback STIXGeneral / DejaVu Serif；数学字体 stix。
- 轴标签 10–11 pt、刻度 9–10 pt、图例 8–9 pt；边框 0.7–0.9 pt、曲线 0.9–1.2 pt；普通二维图四边向内刻度，默认无背景网格。
- 保存 PDF 和至少 300 dpi PNG；密集点可 rasterize，文字和坐标保留矢量，PDF 嵌入字体。
- 正文图主要面积呈现真实数据分布、空间结构、轨迹或模型预测。几个总数的柱状图、处理状态图和调度/计费图用表格或文字承担。
- 每组以一个明确科学问题组织。避免把许多计数、状态和稀疏曲线堆成长卷。
- 在最终缩放尺寸逐张检查：RA 方向、色条、单位、图例、刻度/标题重叠、面板留白、银河面接缝、缺测与零值。
- 图注说明选样、分母、统计量、误差条含义及相关性。代码和版本记录留在图旁的 manifest。

## 6. 当前 v2.4 六组图的具体调整

- F1：footprint_coverage_figure_v24.py 目前 RA0 居中、pcolormesh、灰底、纵向四图，标题与 75° 刻度有重叠。统一为上述全天 helper；正文优先源面密度与真实时间基线分布，面积机会层放附图。现有 1° 方格可直接用格心 scatter。中位时间基线若无聚合，需要从保存结果读取后计算。
- F3：footprint_qso_figures_v24.py 的多行汇总曲线调整为 Fig. 8 的真实分布主图，保留紧凑的同源目录对照。
- F4：当前绘图链通过 full_coordinate_figures.panel / meeting_figures.sky_elements 使用 RA180 居中与重采样填色。新增统一论文 helper，保留历史图。拆为两个紧凑 2×2 子图文件：分量×星等的零点图；参照×星等的收益图。保持 NSIDE32、每格至少30个共同 QSO 等既有统计条件。
- F5：stripe82_figure_v24.py 按 Fig. 10 形成上主图、下残差的左右双分量结构；随 r 的完整性和误差另成一张配套科学图。
- F2：真实逐曝光轨迹有明确方法信息时保留，SDSS 方形、NSC 圆形、band 色固定，同源两分量共享时间轴；按预先登记的代表条件选源。
- F6：条件信息二维图可保留，注明形式误差，空 bin 留白；坐标范围依据实际支持，统一样式。论文排布允许合并或进入附图，以科学叙事决定。

## 7. 2026-12-09 全域验证图与版本标注

- 全域星系科学图的输入覆盖整个有效足迹与所有有支持参考分量，采用独立留出物理身份。成对给出两轴 median 和两轴 NMAD；训练星系另标 calibration_role。
- v2.5 的40核心、29,821星系、50个有效NSIDE16像素属于先导范围。全域交付从全域留出读取，绘图分辨率保持预登记。
- 每像素N与观测组支持同时保存。N≥30可作显示下限，零点不确定度按实际相关性计算；median不确定度与NMAD分别标注。
- 本目录自身零点图使用全部可靠匹配光谱QSO；目录性能差值图使用严格同源对象。更新DESI后给出原有/净新增及各图分母。
- 颜色/DCR图以真实二维位置残差分布、颜色×天顶几何和修正前后趋势为主体，位置单位mas与PM单位mas/yr分开。对系数的单列几个点用表承担，主图呈现机制与真实支持。
- 各图注/manifest保存拟合版本、验证目录版本、固定样本及独立支持。v2.4结果重新排版沿用v2.4科学版本；S82八核心增量恢复保留其区域分母。
- 参照Xiao2025的原始图形结构，新增图围绕全域零点、暗端完整性与精度、色项机制组织；状态、预算和少数总量留在表格。


## 8. 2026-12-10 唯一主样本与最终图组

- 正式图从同一物理源主表生成。主样本使用固定坏flag/源级星等定义；源形态、PM误差、残差、时基、观测mode及参考角色作为字段。按这些条件的分层统计共用母样本，并写出分母；历史long_joint作为条件对照。
- 每个正式结果使用同一个adopted模型。子集中的参考选择/DCR候选用于配对机制图，图注标清其固定对象、物理组及模型范围。
- 当前P1、P2已具有全足迹科学分布；统一主表后一次更新所需聚合。RA标签提高zorder并加细白底或偏移；银河面文字避开中央经度。按最终栏宽完成一次排版核验。
- 同组median采用以零为中心的发散色标，现v2.6的±4mas/yr可沿用作为预先固定范围；NMAD采用有单位的正值顺序色标。各图同一量共色限，溢出值保留统计并用色条延伸。
- 参考纯度/DCR图呈现真实color–color密度、误差与恒星相容区，以及残差对颜色×天顶几何的分布和配对趋势。几个系数、状态和预算用表。
- 统一主图组聚焦覆盖与时间信息、全域星系/QSO零点与散布、暗源外部运动/恢复率、颜色机制及按模式的误差预算。已有HLC/GPS1+/Matterhorn直接复用；源数增长、条件精度和系统零点各有对应证据。


## 9. 2026-12-10 v2.7审阅后的出图安排

- 用户已接受当前参考星系选择；保留既有color–color/光谱纯度负结果作为证据表，后续任务无需反复重画筛选试验。
- 主要图组在唯一采用主表完成后一次更新；同一物理母样本、实际源级观测r、模式和参考角色写入manifest。
- 当前DECam VR仅152留出测量、5夜和1个满足数量阈值的中位点，放入支持/系数表。DCR主图使用有足够真实二维分布及观测组支持的SDSS r、DECam g/r，区分位置单位mas与自行单位mas/yr。
- 对新入口的23<=r<23.5与r缺测给出实际样本支持；有限解数量、联合长时基精度和全域零点各使用相应分母。模式分层属于同一主表的科学读出。
- 工序、预算、少量计数、系数和通过/失败状态继续用表格文字。执行以docs/current_task.md为入口。


## 10. 2026-12-12 completed master and paper preparation

- The completed v2.7 figures use one adopted master. Preserve those scientific inputs and use the same parent when adding HPM or accepted calibration updates.
- Select approximately six to eight coherent main-paper figure groups. Reuse completed full-footprint maps and density panels. Sparse coefficients, stage counters and resource totals belong in tables.
- Show joint multi-epoch and single-survey precision as observational strata of the same master. State the mode and actual source-r definition. Keep the weak deepest all-mode result visible alongside the better-supported joint result.
- Colour/magnitude panels should show genuine position-residual density, observed colour×tan(z), per-band magnitude, and paired trends under matched conditions. Separate the physical model and independent PM transfer. Draw sparse coefficient/CI evidence as a table.
- HPM figures should show useful real time–position trajectories and supported recovery/false-association distributions versus speed, magnitude or time baseline. Preserve provenance and the actual detection-opportunity denominator.
- Use existing paired-star tables for finer magnitude bins only where support is sufficient. Keep HLC/GPS1+ difference scatter labelled with shared-input/external-error context.
- Maintain RA=270° centring, decreasing RA, Mollweide-style scatter, white background, purple Galactic plane, shared colour limits and full units. Check final journal-size rendering once.
- The assistant writes paper text and final narrative. Codex provides figure files, reusable table data, factual caption inputs and compact provenance.


## 2026-12-12 v2.8 publication refinement

The current catalogue and figure evidence are documented in [the systematic review](../reports/review_v28_20261212.md). The assistant writes final scientific captions and manuscript prose; Codex provides figures and exact source metadata.

- Main-paper footprint and baseline panels must follow actual observing support. Replace the all-parent formal J2015.5 baseline map with supported joint-multi-epoch baselines inside actual coverage. Weak short-baseline extrapolations can occupy unobserved sky; keep that full-parent map as a separate diagnostic.
- Draw HPM recovery from the retained held-source distribution using supported continuous speed/magnitude bins or a compact recovery heatmap with opportunity counts and intervals. Put a few rare high-speed limits in a table.
- Distinguish marginal, group-centred magnitude residuals from multivariable conditional coefficients. A line over a density panel must represent the statistic actually displayed.
- Keep held-galaxy and QSO zero-point maps together in the scientific argument, with identical physical scales for comparable panels and explicit magnitude/source-class populations.
- External stellar comparisons must state external uncertainties and shared-input assumptions. Positional recovery, fixed-vector tolerance and normalized-residual agreement have separate meanings.
- Refresh only figure inputs affected by an accepted catalogue amendment. Reuse valid same-master QSO, galaxy, stellar and trajectory panels. Supply a numerical/figure change manifest for the assistant's manuscript.
