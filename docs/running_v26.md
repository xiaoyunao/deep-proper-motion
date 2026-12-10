# v2.6 分片、回执与复核

公开基线依次为 v2.4 科学目录（54c9ce5）、v2.5 审阅输入（1171b96）与交接文件（591887d）。私有输入从个人 PScratch 中的 v2.4/joint、v2.5 和已签名的物理观测档案读取。v2.6 的计算、临时文件与数据回执写入独立的 v2.6 目录。

## 在 Slurm 中运行

在个人 PScratch 部署本分支的固定提交，保留树内 scripts/v26-worker.sh、scripts/v26-submit.py、scripts/v25-submit.py、scripts/dispatch-v24-intake.py、src 和使用的配置。DPM_ACCOUNT 取已核实的项目账号。每个请求独占预算锁，同时读取所有已登记父作业的 sacct。40 个新增计费 CPU 节点小时包含失败分配，常规生产预留 2 小时用于闭合、认证与出表。共享节点按实际 AllocTRES 归账，整节点按最多 256 个硬件线程记账。排队的预留与已经消耗的核时分列。

每项作业的参数依次为名称、CPU 数、GiB、分钟、deep_pm 子模块和子模块参数。例如在已签名的真实普通八核心增量完成后，从部署目录运行以下命令进行物理身份闭合。

```bash
python scripts/v26-submit.py --after "$INCREMENT_JOB" -- ordinary-ledger 8 18 70 increment_closure_v26 ordinary
```

| 科学输出 | 可恢复的阶段及检查 |
|---|---|
| 全域留出星系 | reference_intake_v26 分区，reference_visits_v26 回接真实历元，held_sky_v26 regroup 按物理身份合并。512 个桶分别计算自由自行及共同参考响应，galaxy_map_v26 按实际支持面积汇总。reference_check_v26 是有界数值测试。 |
| 光谱与外部恒星 | spectroscopic_update_v26 处理正式 Matterhorn 成品。matterhorn_strict_v26 在同一对象上映射旧目录。GPS1+ 的 VOTable 可以先用 xfer 传至个人 PScratch；gps1_comparison_v26 在计算节点验证 TABLEDATA、列和截断，匹配从 J2015.5 传播到 J2010 的源。star_density_v26 才产生公开二维计数。 |
| 颜色与误差 | color_trial_v26 仅从训练星系与训练观测组估计模型。在独立组读取检验星系的天顶方向残差。color_pm_v26 使用原始成员与保存的权重比较同源 QSO、亮星和 HLC。提供 --sdss-sas 可读取实际 SDSS 颜色误差及共享 i 波段误差。系数/组误差尚未传播的结果只可作为条件比较。 |
| 整组位置预测 | group_prediction_v26 从首个固定物理身份桶按 SHA 抽取最多 4,000 个留出星系。整次早期 SDSS run 或整晚晚期 NSC 从位置和斜率拟合中移出，共同参考的同一抽样同时传播到训练与检验位置。 |
| 暗源增量 | incremental_catalogue_v26 按签名恢复。increment_closure_v26 关闭共用检测及相邻源竞争。boundary_increment_v26 根据已有物理成员恢复 J2015.5 归属，使用 --include-boundaries 生成独立归属版本。stripe_increment_v26 评价固定 HLC 分母。mother_catalogue_v26.open_mother 提供完整 4×4 协方差的只读联合查询。increment_aliases_v26 仅从已闭合的检测成员恢复 NSC 归档別名及真实 SDSS run/camcol/field/行号，与旧母表一对一交叉核实；同一外部别名的多个地基候选分别保留。 |
| 高自行 | motion_rescue_v26 与 motion_ordinary_v26 使用地面检测产生候选，再读取 DR3 检验身份。分别报告挑战样本和普通区机会。对已经使用过某一历元的候选，删除该历元后重估的残差属于条件检查。 |
| 论文图 | 只同步经核验的去标识汇总。paper_qso_v26、paper_galaxies_v26、paper_dcr_v26 与 paper_stars_v26 使用真实支持条件制图。variance_density_v26 及 paper_variance_v26 显示按真实时基和单／多 run 分组的条件方差分布。mother_density_v26 及 paper_mother_v26 只在全域所有者闭合后绘制全源密度，先复现基线掩膜内的 85,209,477 个唯一源。保留原始输入版本、单位、图示分母和共同对象定义。 |

仅对缺失或明确失败的分片重新提交。已经完成的私有输出通过 JSON 回执和 SHA256 验证。尚未通过同源检验的候选、跨归属待定状态、无法取得正式外部表的项目和稀疏天区在科学表中分别记账。

## 全足迹归属与科学样本

全域双向成员核验以 `all-owners` 为范围，合并来源块内的解和跨核心的 J2015.5 归属。全域先运行 `wide_ownership_input_v26`，再运行 `wide_ownership_v26 --pilot-first --workers 12`。来自所有来源的同成员键集中到相同分区；按原始检测 ID 的分区处理共享成员，球面位置竞争包括 NSIDE16 的完整邻像素。首个真实对照用原八核心的每一列、两个方向执行 EXCEPT ALL。母表目录的 `signed_parts` 保存每个私有终态 Parquet 的 SHA。该分区实现取代在一个 SQL 窗口中排序全域有限候选的旧入口。随后以同一私有回执运行 `wide_member_links_v26 48`、`mother_density_v26` 和 `stripe_increment_v26 --all-owners`。后者使两个版本的真实源共同参加 HLC 的位置竞争，同时保留先固定旧匹配的历史回执。

地面联合视图 `ground.recommended_long_joint` 以双巡天、至少三个测量、时基至少五年、两轴形式误差均不超过 10 mas/yr、标准化位置残差 P68 不超过 3 及唯一身份选取。M0 原入口已执行残差检查，`original_recommended` 单列保存旧标签。新增源保留独立的 `incremental_long_joint`，地面推荐样本可以按任意形态查询。对两端时基、单巡天解或绝对零点有特殊要求的使用者，可按模式、成员和校准版本复核。HLC/GPS1+ 的群体结果提供适用条件，单星真实运动仍有误差。

在全域 `candidate_ledger` 查询原始退出原因时，`status=cross_owner_deferred` 指来源块的中间状态。应读取 `final_disposition` 和 `final_ground_key` 判断该候选是否已由另一核心接收。对照记录保留原始成员键、来源核心和归属修订，候选退出行数与最终唯一物理源数分别计账。

全域 HLC 共同竞争完成后运行 `mode_validation_v26`。原推荐、增量长基线、其余联合双／多历元与两种单巡天模式分别统计。以旧 M0 单独参加匹配时重现 1,607,072 个正式光谱对象作为基准，再读取全体有限候选的竞争结果。每档和外部星表的三方比较均固定在该档的同一批光谱对象上。

### 密集来源与回执读回

当一个来源内的拟合成为节点的主要耗时时，可在独占的已登记来源上运行 `dense_increment_v26 WORKERS CORE`。它先生成完整的球面候选和邻源竞争集合，再将独立轨迹分给同一计算节点上的进程，按原始顺序写出成员、稳健权重、自行和协方差。以 `--compare` 对已有签名的来源复算，可逐字节核对 Parquet。一个 0.6 GiB 真实输入的四进程复算重现了串行 SHA。此比较使用 PScratch 上的临时输出。

常规分片的 `footprint_increment_v26 SHARD 6 WORKERS --defer CORE ...` 可避开另行处理的密集来源。所有子任务完成后，在相同分片上用 `--verify-only` 流式核对输入与边界 SHA，并生成该完整分片的汇总。只有 `.part` 的来源仍待恢复。若原分片超时只剩一个来源，`dense_increment_v26 WORKERS CORE --readback-shard SHARD` 可完成它，并保留同分片其余已签名结果。利用正在计费的节点补算时，负责相同来源的备用作业须等待前一分配结束，避免两个进程写同一分区。

### 地面源与参考星系的关系

在 `open_mother` 返回的只读会话中运行 `calibration_role_v26.attach_roles(db, base, core)` 可按来源块查询 `ground_calibration_role`，省略 core 时按全域查询。用 `physical_id` 与 `ground` 连接。训练身份逐一来自实际求解的 C0 分量索引，留出身份来自同一冻结参考图。关联依据是同一物理检测 ID。视图区分训练星系、留出星系、被图筛选退出的训练侧星系、成员指向多个参考身份和缺乏参考成员证据。恒星科学分析可显式排除训练身份或竞争成员。原生清单里没有匹配证据的源，其物理类别仍未知。

全域成员清单完成后，`catalogue_reference_roles_v26` 将有确切成员证据的地面源及其角色写入 PScratch。生产科学查询可在同一会话中调用 `catalogue_reference_roles_v26.attach_published_roles(db, base)`，直接读取 `ground_with_role`。该视图也为未连到参考成员的有限解提供显式状态。以 8 个普通区作实测读回，155,814 个源中 13,930 个连到实际训练星系，5,769 个连到留出星系，136,115 个缺乏直接参考成员证据。[八区回执](../results/summary/v26_calibration_role_ordinary_summary.json)

光谱验证最终读取 `qso_reference_roles_v26`。对照在原 M0、净新增正式 Matterhorn 以及竞争后的盲目录中分别进行。用地面真实成员键连接到参考角色，排除连到训练星系或同时指向多个参考身份的解，之后重新计算固定谱源的三目录精度和分母。它检验实际成员泄漏，曝光零点的公共误差仍由观测组与星系留出评价。

### 已验收全域地基解的读取

在 NERSC 的项目 Python 环境及 Slurm 分配内，以下查询直接返回逐模式计数。逐源数据、成员与参考证据留在 PScratch。

```python
import os
from pathlib import Path
from deep_pm.mother_catalogue_v26 import open_mother

base = Path(os.environ["PSCRATCH"]) / "deep-proper-motion"
with open_mother(base, "all-owners") as db:
    print(db.sql("""
        SELECT mode, count(*) AS finite_sources,
               sum(recommended_long_joint::INTEGER) AS long_joint
        FROM ground GROUP BY mode ORDER BY mode
    """).fetchall())
```

`ground` 是冻结 M0 与唯一新增有限解的并集。`original_recommended` 保留原选择，`recommended_long_joint` 是统一长基线条件；单巡天和两次位置的解另有模式。`increment_diagnostics` 保留与其他增量或原来 M0 竞争的状态。成员前缀和天空邻域的签名可通过 `wide-owners/final.json` 与私有目录文件核查。面密度使用相同 0.025° 积分单元归集分子和面积。

`identity_buckets_v26` 读取已核验的逐来源外部编号，先按实际观测编号连接原生行，再按地基成员和原生编号计算双向多重度。`reference_buckets_v26 --evaluate-spectra` 依次按检测和物理源连接冻结参考训练索引，最后在固定光谱匹配中评价直接成员重合。`bounded_mother_audit_v26` 从发布的双向对应独立重算各原生状态，并对全部跨区转交记录双向逐行核验。各分区带签名，重试时重新检查输入和输出校验和。

最终光谱图使用 `recommended_qso_v26`。它在已冻结的竞争配对中取原 M0 和新增长基线解，按实际成员剔除训练重叠与混合身份，逐类重现独立读回的分母，然后对合并后的对象直接求分位数。空间位置采用目录 J2015.5 坐标，网格为 NSIDE=16 RING。聚合回执保存完整样本与三方严格同源样本，以及每个显示网格的实际数目、零点、散布、P68 与尾部。

最终私有产品位于 NERSC 的 `$PSCRATCH/deep-proper-motion/v2.6/`。地基解和归属在 `closure/all-owners/`，原生身份和参考角色在 `identity/all-owners/`。从 Slurm 中使用 `open_inventory(base, "all-owners")` 可查询 `ground`、`nsc_input`、`xiao_input` 和 `candidate_ledger`。两个原生目录视图分别按各自的归档行定义，`physical_id` 只在可确证的地基对应上有值。训练成员排除可通过 `attach_published_roles` 的视图补充。全域逐源查询应按需要选择列或分区；公开数量和论文统计可直接用下列命令核对。

```bash
python3 scripts/check-v26-science.py results/summary
```

该读回联合核对六片来源、唯一物理归属、两套原生行分母、相同支持掩膜的面积与数量、HLC 竞争、光谱参考成员排除、合并后的真正三方同源分母及实际资源账本。
