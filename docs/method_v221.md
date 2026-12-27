# v2.21 | 固定轨迹和选型复核

[预登记](protocol_v221.md) · [采用表](../results/summary/v221_solution.json) · [科学表](../reports/v221_science_tables.md) · [结论](../reports/experiment_A_v2.21_main_solution.md)

## 证据边界

原始位置、标定图、参考抽样和外配只读。用 v220 私有 A 全表 SHA、角色内身份、逐检测、观测组/时刻与折哈希，逐块读回旧结果 SHA、同一 sid 顺序和每条结果。原样本及星团权重定义见 [v220](method_v220.md)。v221_lock 只读取元数据做选择，结果列仅随成员复制。B 先取 A 评价区剩余物理身份，再取既有 v219 seal 中全部 11 个能提供 22–23 等外测点源的块，未重建参考图。每块每类上限 200。哈希分流不按目标运动或残差。普通重复组隐藏外测，仅用位置。旧区和补充区各自报告。B 不是未曾披露的外部盲检。

[旧隔离记录](../results/summary/v219_isolation.json)检查活动参考重合，[历史组核验](../results/summary/v219_history.json)覆盖早期试验。v221_lock 扣除整个 A 的训练、锚、参考及测试物理身份，冲突按检测及非空 Gaia 号整轨排除。只在已有角色和归并记录内保证，未能从旧匿名参考核反推全部跨版本别名。B 外区的 GPS1+ 有 21 个相对 A 新 run，HLC 和 QSO 各只有 1 个。与 v2.13–18 相比，外区预选后 10 个身份有原 indep 标签；进一步合入 v2.9–12，原 seal 全集无两端全新的轨迹。独立外配、天区独立、时间独立和绝对零点独立须分开。

沿用 [v219 选择](../reports/v219_selection.md)、[历史来源与交叉依赖](method_v219.md)。HLC 共享 Stripe 82 地基位置，GPS1+ 也有 SDSS/Gaia 依赖，按原一对一配对和本表减外表方向、原外表分量误差平方相加，交叉协方差未知。保留项目观测 r 分档与外表 refmag 同档，不做带系强等同。亮 Gaia 的每次五参数位置投影用该方案实际终权拟合四参数，再取自行之差。QSO 和独立留出星系以静止为参照，后者没有统一项目 r。NGC 5466 仅外部均值加独立 CMD 候选。COSMOS 的测光交集没有合格逐星运动，HST 内区不扩大，无第二个可按同一环带和旁场验证的星团。不能凭这些材料认证暗星绝对运动。

## 位置与传播

正式位置依 [J](method_v212.md)，以实际历元和投影 Jacobian 处理测量和 50 mas 底噪。组平移和参考重解随模型同步。APO r 保留上游处理。全波段使用原成员。W 是终权二维稳健 GLS，最多 8 步，权重 min(1,6/(4+d²))。同一轨道共享颜色和星等误差。48 份参考与系数扰动经过同一影响矩阵，保留其交叉项。群体以带符号权重合成再取方差。未加经验缩放。输出 J2015.5、角位置度、东/北自行 mas/yr，cov4 采用原 J 交织位置与自行顺序，位置微分为局部 mas。

v220 的 mix 用标签包含大写 S 判断早端，导致目标和标定恒星都漏项。当前独立开关为 (换 k, 早 M, 晚 M)。附表 badmix 仅重放旧错误，SN=011，S=010，joint=100，mix=111。星系只走原星系系数。新 M 仅对 17–20.5 有效点源，未覆盖保持父解。old、switch、sign、all 依次为旧网、开关、符号、双修。星网用自由轨迹先消元，分量内常数和时间斜率为零空间，星系定长期漂移，沿用原支持与秩检查。

若 n 是扣除量扰动，w 是独立位置噪声，p 是测光引发的扣除量扰动，锚残差变化为 w−n−p，Gaia 约束另减真实五参扰动。局部解变化 z=A(w−n−p)。目标扣除量合并 n+z，再以 −H 传入自行。旧代码用 w+n+p，错误叠加可抵消共模。目标单源测光按导数单独加协方差。04 图为固定两端星系图下的真实恒星运动注入，J/T 空间零点仅用星系，恒星运动不会改变任何网格节点。静止输入不动，按实际时刻、位置 Jacobian 注入、重做稳健拟合，两个梯度按每块测试子样本归一化。星网与 Gaia 失配只作机制诊断，参照 [v220 注入](../results/summary/v220_extra_eval.json)。T 从历史签名节点和 48 列插值得到，差分覆盖保存的位移响应，不重新估计核权或训练系数。

## 统计及复算

四格始终按 J、T10、T01、T 顺序。T10、T01 分别只减早或晚端 T 位移及其同步扰动，两个终权解分开重拟合。无支持时回退，实际应用以超过 1e−5 mas 计。T 来自双端星系，不能把施加位置理解为巡天误差的因果归属。统计 JSON 的 estimate 用 metrics 列顺序，ci 依次是原值、减 J、减 T、绝对值减 J 绝对值；factorial 为早先、早后、晚先、晚后、交互、合计、早平均、晚平均。delete 保存三路删组，risk 的顺序是绝对偏差两轴、P68 恶化百分数、尾率和覆盖偏离两轴的百分点。少于五组、退化以及细分诊断只作描述。普通组仅解释 hn、hs 两个留出列。位置分类按整次扫描或整晚剔除，固定身份哈希挑一条计分。split 为 J 在 run 和晚夜各自按组编号交替分半，两个半部都跨巡天，差除以 √2，只是重复性。

固定 7/15 场在 pair_eval.fixed21/22，保留 R>0 和 |span−13.78518|≤4 年。stats_eval 中的 8/18 是未加这两项限制的宽样本。每场圆心为组内方向中位归一，球面弦长截取，种子 219，平行搬运同一场基底。半样本 5+5 或 2+3，均值按人数取；检查量为 R²−D²/2−平均内积。extras 的 crowd 是原形态类别敏感性，真实近邻竞争在 numerical.neighbours。星团八层按层内亮暗较小人数配平，旁场按原面积比例扣除。共享 48 列区间与条件空间层重抽分列。多变量对照是共域检查，不能分离亮度、颜色、实际运动和拥挤的全部依赖。旧训练 k 与 M 分块估计，跨训练与历史参考之间的缺失交叉项、非线性重定权及外表公共误差均未完全计入。

### 命令

本地以仓库根目录为工作目录。仅在 NERSC 设置 DPM_ACCOUNT 为既有 CPU 账户。采用私有代码快照，仅放 src/deep_pm、scripts/v221-* 及 docs/protocol_v217.md 至 v219 和 v221。须有历史只读数据及 v2.4 运行环境，使用空的 v2.21 输出空间或隔离副本，禁止覆盖历史锁表。已签结果直接校验，勿重复分配。下列为从零复算顺序，登录端只运行分配器与账本。

```bash
python3 scripts/v221-submit.py status
job() { python3 scripts/v221-submit.py interactive "$@"; }
job 8 10 pilot
job 8 16 lock
job 14 20 stats +dev
job 8 12 checks dev
# 仅同步公开汇总，本地运行 python3 scripts/v221-choice.py；核准 6b47059 的选择
job 25 22 stats +eval +inside +outside
job 8 12 checks eval
job 22 10 pair eval dev inside outside final-dev final-eval final-inside final-outside
job 8 12 eval
job 14 16 final open J-dev J-eval J-inside J-outside
python3 scripts/v221-ledger.py
```

同一份脚本与输入重放。开发阶段的文件签名以冻结的 stellar_work_v221.py 为准。原始表文件、样本顺序和结果摘要见 pilot、lock、proof_*、J_*。私有结果按阶段 private_J_*.parquet，配套 private_index_*.json 逐块记录成员和对应输出。pmra 是含余弦的东向，res_e/res_n 在普通组存地基值，不能当成相对零误差。公开端仅显式同步 results/summary/v221_*.json 同名去前缀的清单，不能复制私有目录。运行 `python3 scripts/v221-tables.py` 重建四组诊断和表，`PYTHONPATH=src python3 -m pytest -q tests/test_choice_v221.py` 检查闭合。
