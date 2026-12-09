# 外部自行及光谱样本的使用条件

## 光谱 QSO

M0 最终源和成员先冻结。已有光谱档案由 DR16Q 和 DESI 联合构成。Matterhorn 使用官方累积 QSO 成品的目标位置与光谱身份，同时保留重复观测、TARGETID、独立天空身份及盲目录匹配这四种分母。正式表的部分分类字符串采用变长 FITS 堆编码；私有表保留原始行索引和数值质量列，可回查归档光谱。新身份采用观测 LS r。完整统计及图见[光谱结果](../reports/experiment_A_v2.6_color_completeness.md)。[DESI QSO 数据模型](https://desidatamodel.readthedocs.io/en/25.3/DESI_ROOT/survey/catalogs/RELEASE/QSO/SPECPROD/QSO_cat_cumulative.html)

## 恒星

| 成品 | 实际核查 | 科学用途和限制 |
|---|---|---|
| SDSS Stripe 82 HLC | 已有签名的恒星匹配与 397 个核心的机会、退出记录 | 主要暗星外部对照。分别报告原有、增量的分母和实际散布。两套自行共享部分 SDSS 历元。 |
| GPS1+，I/351/gps1_p | 实际 VizieR 接口将 J2010 的两轴位置命名为 RA_ICRS、DE_ICRS，列名与 CDS 定宽文件不同。抽查同一坐标得到真实 TABLEDATA。收到只有字段描述的响应时须重取。 | 用 PS1 r 星等、Flag 和实际早期 run 分层。保留 pmx、robust 和 MCMC 定义。主比较采用无显式 Gaia PM 先验的交叉验证解。地面位置传播到 J2010，双向唯一检验，另作 7″ 位移对照。 |
| Munn 等 deepPM | 文献使用 CasJobs 共享库 public.deepPM。匿名 DR17 SkyServer 的表存在性查询返回无此对象。 | 尚不能确认该共享库在原版 CasJobs 的访问权限。需要可读的 PMStar、PMGalaxy、Observation 及模式说明，核验 SDSS 与 Bok 年份重叠。 |
| Qiu 等 HSC–S82 | 已查论文及数据可用性说明，公开给出上游输入入口。尚未核验作者 555,529 颗恒星的最终 PM 成品下载。 | 需要逐源位置及历元、观测框架两轴 PM、误差、星等、质量及太阳反射运动约定。 |
| Fajardo-Acosta 等 COSMOS | Caltech 记录文件清单列出预印本与期刊 PDF；项目页面提供论文入口。尚未核验 11,519 个点源的机器可读 PM 表。 | 需要 HST ACS 与 HSC 匹配的观测框架 PM、历元、误差及质量标志，再判断真实地面重叠。 |
| HACKS | v2.3 三个中央场与现有地基暗端合格源的交集为零 | 星团中心的 HST 高精度无法替代共同源机会。 |

GPS1+、deepPM 或 HLC 与本项目共享早期测量时，两目录差值的协方差应为两者协方差之和减去交叉协方差及其转置。若交叉项未测，给出配对差值和条件分层，单目录随机误差仍须独立约束。[GPS1+ 成品说明](https://vizier.cfa.harvard.edu/ftp/cats/I/351/ReadMe) · [Munn 等](https://doi.org/10.1088/0004-6256/148/6/132) · [Qiu 等](https://academic.oup.com/mnras/article/501/4/5149/6054531) · [COSMOS 存档](https://authors.library.caltech.edu/records/8qtqw-50k24)

## Gaia 与上游位置标定

NSC DR2 在单 CCD 上使用传播至成像历元的 Gaia DR2 参考星校准 WCS。地面盲源拟合输入来自 SDSS 和 NSC 实际测量；共享上游基准影响与 Gaia 的独立性。DR3 仅在较亮、误差与 RUWE 有支持的恒星上检查一致性、颜色响应和运动关联。SDSS 发布 r 位置已有基于颜色的天测标定，候选项针对发布坐标的剩余 DCR。站址分别取 Apache Point、Blanco、Mayall 和 Bok，并用各次实际时间投影天顶方向。[NSC](https://datalab.noirlab.edu/data/nsc) · [SDSS 标定](https://www.sdss4.org/dr17/algorithms/astrometry/) · [Apache Point](https://www.apo.nmsu.edu/) · [Mayall](https://desi.lbl.gov/trac/wiki/PublicPages/MayallZbandLegacy/NotesforObservers/TenDegTwilight) · [Bok](https://astro.arizona.edu/bok-23m-telescope)
