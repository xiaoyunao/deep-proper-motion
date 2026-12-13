# J 的生产定义与重放约束

以 7ba537d 的身份、成员顺序、观测时刻、原生质检、参考角色及已裁决运动修订为边界。[预登记](protocol_v212.md) 与模型文件哈希先于测试结果固定。[响应表](../reports/v212_terms.md) 的估计值和采用值分列。

## 位置、颜色和测光

在每次曝光的局部东、北坐标计算

$$
a=k(c-0.7)\tan z\,\hat z+L(c-0.7)+M(r-21)+V\delta m,\qquad y'=y-b_g-Ja .
$$

这里的 $J$ 是局部角距离到该分量切平面的正向 Jacobian，$b_g$ 是平面观测组零点。$c$ 为可核验的实际 SDSS 扫描 g−i 中位数，使用已选天测成员中的相应测光。以 TT 还原 UTC，按台址、时间和每颗源的位置求天顶单位矢量。方向按相邻 UTC 分钟插值。SDSS 用每个真实 run 的 r 坐标，保留上游折射处理。APO r 是静态项相对规范，额外 k 为零。没有假定早期坐标完全没有系统误差。

- SDSS 中的 type 6/3/其他给 +1/−1/0 票。无 SDSS 时使用 NSC CLASS_STAR 的 0.8–1 / 0–0.2 / 其他。平均票数正值启用点状响应分支。其余源只用可识别的星系 k。此列不决定入表，也不代表参考训练成员资格。
- DECam g/r/z 允许 k，要求 −1 ≤ c ≤ 4、传播方差在 [0,0.25] mag²、几何有效且 1 ≤ sec z ≤ 5。点状 L 只取东向，需要合格色。点状 M 两轴均可用，独立要求 16 ≤ r ≤ 23.5、代表测光误差 ≤0.5 mag。母表原有已知 r<23.5 的规则不变。既不以 r 的缺失关闭本来可算的 k，也不以缺色否决 M。真实数据中 g−i 来自合格 gri 测光，概念上允许的缺 r 组合并不保证有实际支持。禁用 V。所有有效弱带和缺色历元均保留。
- 未应用项取零直接位移，无外推或替代颜色。该零表示没有依据修正。未知色散不作为零方差物理项解释。在同类同条件验证中量化未校准风险，不给每源任意加一个无数据支持的系统误差。训练参考星系使用其独立测光和同带 k。组响应即使在无直接改正波段也可能非零。

## 参考架及误差

重用已签名拓扑、精度、天顶几何和参考星系索引。以星系 k 修改观测向量，四个完整分量各自迭代重解，保留 NSC 中位规范和同步抽样次序。以最终稳健权重重算系数的图响应，在每个参考实现叠加相同序号的星系系数扰动后重新对齐规范。目标直接项与参考项共同传播，未把同一组对不同恒星的影响当成独立噪声。

源位置和自行在 J2015.5 联合四参数拟合。两轴原生误差分别加 50 mas 底噪，再经正向 Jacobian 变换。每次测量为完整 2×2 精度。IRLS 权重为 min(1,6/(4+d²))，至多 8 次。在固定终权下以标准 ICRS 状态的影响矩阵 H 传播。协方差行列顺序为局部东位置、μα*、局部北位置、μδ，位置以 mas、斜率以 mas/yr 计。PM 方差分项顺序均为东、北。

1. 原生 SDSS、原生 NSC 和底噪各乘 H 和实际稳健权，不将同夜重复解释成多条独立长时基。
2. 48 个配对参考与系数实现先逐源加和，再算样本协方差。shared_reference_var、direct_coefficient_var 与有符号的 reference_coefficient_cross 三者相加才是 PM 的完整公共项。参考项已含系数引起的图响应。
3. photometric_var 来自每源共享的 c 和 r 扰动。g−i 方差由参与扫描的 g、i 方差求和再除以有效数平方，超过两次时乘 π/2 作中位近似。r 用母表代表测光误差。r 与 g−i 没有共同通带，缺少额外协方差时采用零互项。k 和 L 使用同一次颜色扰动。未建模的跨带标定相关性、未知色偏差及训练自包含的额外交叉项不在条件协方差内。
4. 远距外推的极短时基解可能在双精度格式下失去正定性。仅在 Cholesky 失败时检查标准化矩阵，最小特征值低于 −64 ε 或非对称超过 64 ε 即拒绝。其余在对称化后将非对角元乘 1−96 ε，保持对角元不变并重复 Cholesky。记录 covariance_roundoff。这不提供额外的运动学信息，极短时基仍须谨慎使用。

## 目录读取与复核

在 NERSC 计算节点已加载项目运行环境后，使用仓库 src 包和独占的作业临时目录 TMPDIR。只有 release.json 完成签发才可读取。整表查询会跨版本拼接物理身份，需预留单节点内存与临时磁盘。需要计数、方差或星等分布时先查 [summary](../results/summary/v212_summary.json)、[applied](../results/summary/v212_applied.json) 和 [variance](../results/summary/v212_variance.json)，避免用多次宽表扫描生成相同汇总。

```python
import os
from pathlib import Path
from deep_pm.unified_release_v212 import open_master

with open_master(Path(os.environ["PSCRATCH"]) / "deep-proper-motion") as db:
    db.execute("SET threads=32")
    db.execute("SET temp_directory=?", [os.environ["TMPDIR"]])
    db.execute("SET memory_limit='260GB'")
    print(db.sql("""SELECT mode, count(*) AS n, sum((n_k>0)::bigint) AS direct
                    FROM master WHERE main_joint AND status='finite' GROUP BY mode"""))
```

单入口在 v2.12/release.json。依赖早期原始成员、运动别名、配对与状态分片，不能单独搬动这些目录。不要在登录节点查询大表。保留原有 owner 和 origin 作为身份谱系，正式 scan_zone 以新解 J2015.5 位置判断。字段 main_sky 是区域交集，main_joint 还要求联合模式。极短拟合外推位置可能移出足迹。无解行保留原状态和原因，坐标历元按 reference_epoch，不伪填自行。

- 用 fit_ids 还原真实测量。历史旧模型的 confirmation_* 与 trial_* 列仅指历史控制样本。当前版本使用 adopted_model_sha、calibrated_frame_sha、reference_component、reference_model_sha、colour_support、mag_support、response_pointlike、n_core、n_k、n_l、n_m 与 chromatic_support。cov4 为行优先 16 元向量，DuckDB 的第 6 和 16 元为两轴自行方差。source_checkpoint_sha 保留原始成员来源。
- [生产入口](../src/deep_pm/unified_sources_v212.py) 先比对参考和归属签名，再核验原分片、实际检测成员、误差、时标和历史点估计抽查。高自行行以 motion 作为独立处理单元，按已决成员恢复原始测量。每个成功分片有独立的哈希回执。只补未签名分片。
- [闭合](../src/deep_pm/unified_closure_v212.py) 逐桶比较 32 个普通归属桶及 1 个运动修订桶的集合与行数，核对 PM 方差分解、适用性和参考角色。旧内核所有成功调用的运算路径未变，补跑内核仅增加失败分支。最后以 [同表读出](../src/deep_pm/unified_science_v212.py) 及 [入口回读](../src/deep_pm/unified_release_v212.py) 完成验证。图由公开汇总生成，命令为 `python -m deep_pm.unified_figures_v212`。
