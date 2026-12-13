# v2.10 复算与适用范围

[任务](codex_chromatic_closure_and_figures_20261213.md) · [事前规则](chromatic_protocol_v210.md) · [前版主表](chromatic_release_v29.md)

## 一次位置方程

在原公共切平面写作 \(y_{se}=p_s+\mu_s(t_e-2015.5)+b_{g(e)}+J_{se}a_{se}+\epsilon_{se}\)。星系运动固定零，校准点源为光谱 QSO。保留每次物理 run 的 SDSS 发布 r 位置及实际合格 NSC 成员。SDSS [DR17 天测](https://www.sdss4.org/dr17/algorithms/astrometry/)已经用 r−i 改正 r 波段色差，故 APO 的额外天顶项固定零。全自由拟合只诊断残余。NSC 的 [DR2 标定](https://arxiv.org/abs/2011.08868)用 Gaia DR2 参考；共享该框架的 DR3 亮星用五参数传播和地心视差作一致性检查。恒星运动没有进入地基拟合。

直接位置项 a 在每次观测的东、北方向定义。每个仪器波段有一个标量乘 \( (c-c_0) (Z_E,Z_N)/Z_{\rm los}\)，等价于色差乘 tan z 和投向天顶的单位向量。TT 转 UTC，按台址算天顶，漂移扫描用相邻 UTC 分钟插值。C0 活跃星系以曝光时刻和同一星系首个可用早期方向计算投影导数，忽略亚角秒方向差。TT 时间不唯一或缺少波段映射的曝光不加直接项。额外两轴响应包括颜色、稳定源 r−21 和各次本波段星等减源在该仪器波段的中位数。最后一项仅用 10–35 等且星等误差 0–1 的记录，截至 ±1 mag，无可用偏离量时为零。星等误差只作 S/N 代理，未额外设定目标 S/N 硬切。沿用原生饱和等坏标志。APO 两个稳定项取零以定义相对系数，APO 单次偏离项仍估计。无新空间或 CCD 多项式。

QSO 训练先投影掉源截距与物理组截距。训练回归用两轴平均原生方差加 50² mas² 的逆权，三次迭代，最后按观测夜聚类估协方差。联合设计为 10 个剩余天顶项、40 个相对静态项和 22 个单次亮度项。无额外 APO 的纯天顶模型和全自由模型分别从头解算。未收缩估计按 \(\tau^2/(\tau^2+V_{jj})\) 作逐项阻尼；g、r、i、z、Y、u、VR 对应 40、20、10、6、5、15、20 mas/mag，其他项为 5。保留完整收缩前后矩阵和 48 个实现。此规则不表示所有波段同样可靠。活动参考星系仅用同源同带跨夜可辨识的几何响应；星系固定的同带静态偏移与该源同带位置退化，不把 QSO 的静态项搬到星系。星系与 QSO 的系数分开估计。

## 颜色与不确定度

使用观测 SDSS PSF r−i、g−i，枢轴 0.3、0.7。用各次测光误差求两色方差和共用 i 的协方差。每源以中位数汇总，噪声协方差取各次和除以次数平方，超过两次乘 π/2 作高斯中位数近似。按训练 QSO 的 r 分箱（19、20、21、22、23），从观测协方差扣除平均噪声，内禀特征值下限 0.01 mag²。若内禀协方差为 S，该源测量协方差为 V，则后验均值为 \(\bar c+S(S+V)^{-1}(c-\bar c)\)，协方差为 \(S-S(S+V)^{-1}S\)。一颗源各次共享同一对颜色抽样，独立用原观测颜色划分配对层。亮星应用相同训练关系只做转移诊断。参考星系采用实测 PSF 颜色，未逐一恢复其测光后验。NSC g−i 转换只做重叠检验，未用于填充主样本。

## 参考响应与稳健拟合

设 Sg 为消去星系位置后的二维组正规矩阵。将星系直接项按同样的冻结权和同样的消元顺序构造右端，解 Sg 对每个波段的响应。把原平移减去这一响应后，再对 NSC 物理组按轴减中位数。由此得 \(\Delta b=b_{\rm trial}-b_{\rm C0}\)。目标的输入是 \(y-b_{\rm C0}-J a-\Delta b\)，APO 直接天顶项即使固定零，早期组的平移也会变。缺色源没有直接项，依然进入配对和参考架响应。各组的扰动从同一实现序号读取。

最终比较用完整二维 C0 位置协方差重新稳健拟合，ICRS PM 状态导数分别传播原参考实现、星系系数引起的组变化和点源直接系数变化，再加共享颜色、源级星等及单次偏离的线性化扰动，合成后取协方差，保留交叉项。直接与参考的线性贡献用原影响矩阵，另给实际非线性重拟合差。条件于 C0 冻结权、参考星系实测颜色、点源成员、估计的收缩强度和已缓存参考扰动；没有重抽所有参考成员后再估计稳健权。训练的夜得分扰动按样本分别生成，不代表所有跨样本大气相关性。形式误差仍不能替代独立覆盖检验。

## 地理和来源

在登记矩形内，用 DR17 rerun 301 的实际 field 边界法向量和截距判定扫描，跨 0° 用球面点积。面积用 0.025° 网格和球面带面积，0.05° 交叉检查。扫描几何不保证该处有合格 SDSS 检测。有限解用 J2015.5 位置，无解行用已存位置。主表 r 为观测星等，优先 NSC MAG_AUTO，回退 SDSS modelMag；星系诊断用早期测量表 magnitude 中位数。仅对新的配对试验，位置分区取同源首条成员坐标，边缘可与 J2015.5 归属有差异。主表、主体统计和发布归属均不受此选择影响。外部 PM 比较按谱表唯一身份回接主表，QSO 统计使用主表 r，唯独新模型配对终验使用光谱参考 r。Xiao 只用地基 PM，NSC 比较不要求 Xiao 有解。保留历史三方分母作校验。

## 复算顺序

使用受账本限制的 scripts/v25-submit.py、scripts/dispatch-v24-intake.py 和 scripts/v27-worker.sh；以本版私有目录为工作根，任务前缀 dpm210，regular CPU 上限 11.781425，留 2 小时交付。Slurm 内使用同一版 src、configs 与事前规则文件。模块均属于 deep_pm，以下命令仅用于已获分配节点。

~~~bash
python -m deep_pm.closure_sample_v210
python -m deep_pm.closure_phot_v210
python -m deep_pm.closure_scope_v210
python -m deep_pm.closure_model_v210
python -m deep_pm.closure_reference_v210
python -m deep_pm.closure_readout_v210
python -m deep_pm.closure_readout_v210 held
python -m deep_pm.closure_members_v210
python -m deep_pm.closure_early_v210
python -m deep_pm.closure_inference_v210
python -m deep_pm.closure_check_v210
python -m deep_pm.closure_check_v210 native
python -m deep_pm.closure_release_v210
~~~

保留旧试验和所有签名。只通过 scripts/v210-collect.py 的明确清单传输聚合 JSON，目录与逐次颜色、成员、响应矩阵、配对、星系及坐标均留 PScratch。仓库中压缩的 JSON 用 gzip 解压后与交付哈希核对。公开图复算使用 `PYTHONPATH=src python3 -m deep_pm.closure_figures_v210 stars fig3 sky_maps native evidence paired_sky`。

## 当前单一主表入口

在已分配的 NERSC CPU 节点，使用本分支 src 和已有运行环境。查询只读，连接会打开之前签发的主表及其外部依赖。

```python
from pathlib import Path
import os
from deep_pm.closure_release_v210 import open_master

base = Path(os.environ["PSCRATCH"]) / "deep-proper-motion"
with open_master(base) as db:
    db.execute("SET threads=4")
    rows = db.sql("""
        SELECT physical_id, r, status, pmra, pmdec, cov4, mode,
               span_years, maximum_group_leverage, adopted_position_model,
               main_sky, main_joint, subday, confirmation_colour_support
        FROM master WHERE key_id BETWEEN -12 AND -1
    """).fetchall()
    assert len(rows) == 12
```

[签发记录](../results/summary/v210_release.json)绑定 v2.9 父版本、选模、支持文件及空间分片清单。保留[父表全部依赖](chromatic_release_v29.md)、v2.10/release.json、decision.json、scope/scope.json、33 个 scope Parquet 及其逐片回执、private_applicability.parquet。签发时重算每个分片哈希。查询时校验父版本、清单、分片回执及确认支持文件。完整回读核对唯一身份、有限解和模式，并抽查 12 个修订键。

- scan_zone 的低两位分别为登记位置、扫描覆盖。main_sky 同时要求两位。main_joint 包括双历元，主精度条件再要求 mode='joint_multi_epoch'。status='finite' 表示有有限解。fitted_sdss、fitted_nsc 表示该解实际使用的巡天。
- subday 表示有限解跨度不足一天。outside_registered_epoch 表示有限解在输出历元落到登记并集以外。两者只作标记。主表保留缺 r、无解及原因。
- confirmation_colour_support、confirmation_visits、confirmation_total 是本次试验域内支持状态、适用次数及总次数。not_tested 表示未参加本次独立确认。父表 trial_colour_support 指 v2.9。两组标志都不能用来推断生产 PM 已改正。采用模型仍由 adopted_position_model 给出。

公开汇总可在仓库根目录用 `PYTHONPATH=src python3 scripts/v210-facts.py` 核验。重新绘图可能改变图形文件摘要，复算时保留原签发清单作对照。

终验 JSON 的 by_scheme.physical_id 是按源重抽样得到的 13 个统计上界，顺序见 order。没有输出对象编号。主导 SDSS run 与 NSC 夜分别取该巡天对拟合斜率影响矩阵范数最大的测量。NSC 按 UTC 加台址经度偏移，以当地平午分夜。
