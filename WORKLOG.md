# 2027-01-01 · v2.30 同源天空、暗端缺测与群体运动

- 追加 scripts/v230、reports/v230_*、docs、results/plot_data/v230。执行 NERSC 访次回查、SQL、旁场替换、删组、独立场均预测和冷复验。修复可空布尔索引、非连续光谱键与整数位宽。高赤纬暗档少 59,021，未达局部修复门槛。NGC 5466 未通过，场级误差未获跨群体认证。
- 运行 bash scripts/v230/public_check.sh 验证清单、分母与区间。9 个父单均终态，失败计费在内共 0.02502170 CPU 节点小时，GPU 0。三验回收 72+13 个临时件。见[结论](reports/v230_summary.md)与[核验](docs/reproduction_v230.md)。冻结 T，不自动启动下一阶段。
- 先导、配对、签发读取及独立复算通过。scripts/v230，results/plot_data/v230，docs 与 reports/v230_sky.md。检查 check_v230.py --sky、audit_sky.py，19367 个格档，241 组独立核验。签发只读。

# 2026-12-31 · v2.29 暗端与群体平均自行

- 基线 8dcc5ee，核验任务包四件。新增 scripts/v229、docs、reports 和 results/plot_data/v229。执行历史复核、冻结身份、反查、曝光差分、星团权重及留场评分。132,885 个仅 X 全部对账，140 个样本源的 191 条早端记录均未通过时间条件。补标签不改 PM。保留 B 与原签发 T。
- 修复清单序列化、访次运行根目录、反查差集键及计算节点配额查询。冷读、原表 SQL、同序响应与独立公开包读回通过。三验删本地 160、远端 472 件。12 父单全部终态，CPU 0.04473090 计费节点小时，GPU 0。见[结论](reports/v229_summary.md)、[恢复](docs/reproduction_v229.md)。小场相关误差不能跨源类通用，不自动扩展研究。

# 2026-12-31 · v2.28 目录保全与同源验收

- 从 8e67c0a 接续，冻结 v2.27 T。新增 scripts/v228、docs、reports、匿名数表和图源。执行 protect、census、pairs、recheck、equal、final 和独立复核。2,524 件私有签发文件与读回完整。全域 262,680,024 人。21–23 共同光谱 1,346,759 人，P68 比 Xiao 降 20.56%。HLC 有改善，GPS1+ 无明确收益，小场绝对均值未通过。
- 修复跨版本读码路径、粗细网格共享内存、隔离环境 PyArrow 及 Gaia 计数大小写。读回原 FITS 核对地基身份。历史缺失成员和星流外参仍有限制。见[流程复核](reports/v228_pipeline_audit.md)与[科学表](reports/v228_science_tables.md)。
- 公开包独立重绘，复核图 05 末位浮点差异。按块序求和后两种线程配置输出相同，统计判断未变。
- 三验后移除远端 4,672 件、Mac 历史 155 件及临时见证 146 件。冷读前后同摘要。终账 0.150677 CPU，GPU 0。执行 python3 -B scripts/v228/v228_verify.py，查[进度](docs/progress_v228.md)与[恢复](docs/reproduction_v228.md)。保留依赖，到此交接。

# 2026-12-30 · v2.27 全域 A 签发

- 执行 wide、seal、widegroups、wideaudit、widescore、nights。238 批 2266 片，262680024 唯一身份，分母差集 0。T 校准不变，加入前缀和空间索引，实测局部支持、群体响应和 159482 人夜数差异。
- 更新 v227 程序、分层表、图源、报告、字段与终账。重放 14655 颗，协方差逐值一致。主档空间 RMS 改善 23.50% / 13.05%，星团绝对均值和亮暗差未通过。累计 15.555113 CPU 节点小时，无在途。公开复验用 scripts/v227-verify.py --redraw。详细资料见 [进度](docs/progress_v227.md)。本轮收尾。

# 2026-12-30 · v2.27 追加全域授权

- 38 片 4950566 源签发。追加 50 CPU 节点小时及 1.6 TiB / 10 万项上限后执行 wideindex 反连接，核回 233 批余量，修复小分量签名导入。见 docs/extension_v227.md 和 docs/progress_v227.md。待小分量回读后按真实入网与时限调度主分量。

# 2026-12-30 · v2.27 首区生产

- count / pilot / produce。33 桶与 A/B/C 分母复核，冷区读回和重启通过。首两片 101182 源。下一步测百万级吞吐与空间，按剩余授权扩区。

# 2026-12-29 · v2.27 生产前核验

- 812620f 三入口核验，scripts/v226-verify.py 78项通过。程序路径重复载入上版而漏 v225，修复后 split_v227 完整回放 14853 人，PM 和整轨误差不变。见 docs/progress_v227.md。下一项核母表和连续片。

# 2026-12-29 · v2.26　实算与独立复验结束

- resolve / calibrate / science / group / audit 读回 269726 条。附加 z 未通过，最暗档 E 联合下限 −0.347，星团 N 暗减亮 +1.094。T/W0 只改报告方差。audit checks 全表协方差正定，分量闭合。22 父任务计 0.278071 CPU 节点小时。
- 索引导入、审计重复键和天区图人数已修。audit verify 查双端、修订、拆分、权重、位移、旁场与普通星。新增用户读表、数表、五组图及公开校验。见 docs/progress_v226.md。没有后续重算和选型。

# 2026-12-29 · v2.26　位置与权重封签

- assemble / replay / weights 已回读。历史同源未舍入差为零，64 次重叠输入的实际扰动一致。3 项合成检验通过。W1 的拆分收益为负，保留 W0，仅改报告误差。锁定后使用 resolve，后接 calibrate / science，完成外检、群体与复验前不宣称可用性。

# 2026-12-29 · v2.26　大样本位置输入

- 执行 v226-submit intake 和 intake extra。汇总 v226_read0–7，已签发 4907980 次输入测量。缺仪器的行只复原物理夜，既有 J 缺支持分支不改。补常规块以增加 control 支持，方案见 protocol_v226。输入分片恢复、归属核对、匿名共享数组防磁盘溢写。
- 新增 assemble/replay/motion/metrics/weights 等。py_compile 和模拟解析轨迹通过，真实网格与外检待验。申请大共享分配未获启动，改为较小分配。

# 2026-12-29 · v2.26　完整 T 预登记与新片先导

- 核对 9320c76、任务书逐字摘要和账本。执行 v225-verify、v226-submit roster/pilot。修复 worker 摘要通配符、模块搜索路径和导入；移除大视图列检查，限制 DuckDB 至 6 线程，解决启动时内存不足。失败计费。
- 新增 *v226、协议和进度。旧设计按推荐位和点源核准。9 个新块含修订对拍，347 人 4186 次通过双端位置与整轨回读；先导累计约 0.01225。按观测支持扩展，不查看目标结果。

# 2026-12-29 · v2.25　验收与交付

- 在 aeb3f8d 预测上执行 score、supplement、evidence、project、audit、repair、closure、readout。113 片同源，NGC 5466、亮星、HLC/GPS1+ 与五折见[报告](reports/experiment_A_v2.25_position_calibration.md)。不升级 J。
- 修正 evidence 的函数导入与形态字符串，独立审计查出旁场系数漏面积比，重建 9 项。readout 分组对象显式迭代。保留失败日志与原摘要，全部父分配计费 0.064527，普通余 3.594850。
- 新增 *v225.py、scripts/v225-*、tests/test_v225_public.py、机读聚合与六图。独立核签 33 区、四格一折、星团及恒星场。执行 py_compile、v225-tables、v225-verify。终态与恢复见[过程](docs/progress_v225.md)。无后续生产排队。

# 2026-12-29 · v2.25　冻结预测

- 核对 51f5090、两池与 33 区签名。Slurm preflight / lock / selection / prepare / predict。补 SID 后重试身份投影，未改筛选。题设五折反号重现，加入 star 首次反号。
- 单曝光历史面板无旧 test。沿 v219 签名和 v224 身份回接 1331 个测试 QSO。新代码在 src/deep_pm/*v225.py。斜率候选与空间图只作证伪。1317918 次预测，下一步固定评分。

# 2026-12-28 · v2.24 独立终核与交接

- 新增 v224 的选择、物理响应、星团、外场、复核代码、六组图、[总报告](reports/experiment_A_v2.24_zero_point.md)与[终账](docs/progress_v224.md)。执行 cluster、physics external、fields、evidence、clustercontrols、audit。辅助控制与 CMD 有 9 个重复身份，整源剔除，封签预测不变。
- 只读 Slurm 核验 33 区及 19 个样例、611 格、折 2 和同步误差。py_compile、pytest 24 项、独立重画 14 幅 PDF/PNG 均通过。16 次父分配合计 CPU 0.0342101，GPU 0，在途 0。正式 J 保留。星团东偏只能局部解释，暗减亮北差未闭合。
- 研究阶段结束。只读保全旧签发与汇总，PScratch 持久副本未核实。原论文与历史文件不动。

# 2026-12-28 · v2.24 冻结预测与配对验收

- P0–P1 新增 *v224 模块、Slurm 分配账、测试和独立样本记录。py_compile、pytest、preflight、roles、physics、selection、predict、evaluate。两次技术失败分别为 Path 类型错误、历史列缺 star，修复后复用已签收片。获 17,364,337 个唯一身份，无缺失。开发 4,472 个天体。611 格北向双差 +0.767 mas/yr。
- 五折含整格与一度缓冲。冻结 316,764 个光谱目标和独立恒星等预测，签收后评分。主空间改善 7.51% [6.24,8.77]，未达 10%。保留 J。下一步只读星团、外检、群体误差与关账，见 [清单](docs/progress_v224.md)。

# 2026-12-27 · 启动 v2.24 并冻结协议

核对 dc810e0 和 v2.12/23 签名。git fetch、iris、squeue、sacct、showquota 后无本轮作业。新增 [执行清单](docs/progress_v224.md)、[预登记](docs/protocol_v224.md) 和机读判据。只读 J/W/E0。先导后依次封存角色、开发归因、五折预测、外部评分与终验，不按评价追调。

# 2026-12-27 · v2.23 交付及清理后独立复验

- P4 完成。storage spill C、pending C 及批后复读。Mac 133 个文件，PScratch 662 个，全部有独立 A/B/C 及终态记录。失败旧分片与保留库通过外链检查，目录链接未改。迟延复测与保留理由见 reports/v223_audit.md。
- P5 完成。final deep open、members、v223-account-storage 和 v223-ledger。36,096 文件摘要、33 分区、跨界检索、原始成员、静止源、高自行和 NGC 5466 复读一致。CPU 0.451973，GPU 0，在途 0。保留 PScratch 唯一副本风险说明。
- 更新主报告、交接、读取说明、进度表和脱敏终账。v223-history verify、history-supplement、v223-redraw-check 复核历史表图、18 对正式图、4 份分表和 3 份图源记录。重绘核验首次把第 5 组四图记成三图，按原图清单更正计数后全通过，未改图或数。59 项测试通过。下一步仅供查询，停止新增任务与旧删除重放。

# 2026-12-27 · 验证旧库实际引用与外链

- storage aux C、legacycheck、spill dry、pending dry。两批已合并的光谱副本分别 1、32 项清理后冷读一致。另一个短作业出现时首次核查拒绝执行，保留拒绝记录，等待调度表单独占用再重验。
- 旧登记 predecessor_index 指向同一上级下保留的正式库。检查只读视图绑定、已验收行数和各别名，原屏蔽检查无法区分邻接的试产目录。lineage 和 legacycheck 仅对已核实的确切引用分流。联合隐藏 597 项、签发负控和 108 路径读取通过。两项预演通过。终验前按 post 核对，禁止重放。
- v223-worker、auxclose、目录读法已同步修订。解析、bash -n、Mac 三验账及 pytest tests/*v223*.py 59 项通过。下一步核两类作业实物和保留集。

# 2026-12-27 · 隔离与首批清理

- storage cohort 同时隔离 65 个目标，必需 v2.12 签发被隐藏时明确失败，108 个保留路径读取与基线相同。history A、Mac B、分批 C 及两地 post 复读。Mac 133 项和远端 32 项已核账。见 v223_audit。首次反查发现两类旧目录父链接，继续保留链接，逐个核对替代身份。
- 更新 cohort、auxclose、facade、legacycheck、pending、worker 及测试。59 项通过。独立证据未通过的对象不能执行清理，恢复时先核 jsonl 和 verified/post 再查新批，不重放历史删除。

# 2026-12-27 · 正式入口与八组科学图

- Slurm final seal、members、inventory、storage。四分量、19 个样例、跨零度 7,697 条记录和 82 个推荐样例通过，128 个冲突桶及修订 5,729,597 次检测未见共享。旧标志跨表类型不同，按原值与类型同时存档，17 行实测回接通过。DECam 原生名回读成功。
- v223 报告、表图、EN 协方差字典、固定配平和单一留出。独立核对后注明 A 面板、156 个 NSC 对应的双历元分母和两轴定义。旧 HOME 根站点映射已查实。B 首次负控提前受字体缓存阻断，须换作业私有临时位置。下一步先核对隔离证据和白名单，再三验执行、批后重放和终账。

# 2026-12-27 · 全表协方差与独立静止检验

- Slurm checks、qsafe、maps。17,836 个签发分片共 518,647,598 份协方差，相关矩阵最大不对称 2.924e−13 以内。退回本征值检验的批中有 24 个最小值非正，均在预登记舍入界内。保留原行和原误差。
- 32 桶及运动桶汇合后，原配对分母 16/16 一致。确认 QSO 最暗两轴区间未获认证，NGC 5466 复核发现共同偏移。检查图时发现原生 c4d 没有映射到 DECam，已安排同签名索引窄列更正。v223-worker、accept_camera、accept_nsc2、accept_members 与跨机核验。pytest tests/*v223*.py 48 项通过。下一步签名冷启动、三验及终核。

# 2026-12-27 · 冻结运动机会与二次误差核验

- v223-motion-report 以原 275,079 可搜索身份重放，J 220,035，通过推荐层 186,152，最高速格 0/25。外表与运动分母分离。v223-provenance 核对签发、15 项及同步响应、预登记和决议证据。
- Slurm 首次遍历完整协方差达 15,000 片后超时，原始索引已逐片验签，改为 512 片回执逐次验矩阵，终核另验完整 SHA。分区光谱连接和冷读、缺席隔离另设检查。pytest tests/*v223*.py 43 项通过。两地未删，先核队列和清理回执。

# 2026-12-27 · J 全量分区与观测机会

- v223_index、verify、area、external、catalogue 和清理防护。Slurm 33 桶原签名对齐，两种键分别 902,921,192 个且全局唯一，替代身份无残留，73,920,227 个推荐候选。分量、观测机会和同源恒星已核。全覆盖无重拟合。
- 早期外配将 gal: 留出伪键当主表键，按角色分开后普通源零差。运动搜索缓冲不能当机会分母，重放限制在冻结 ID。初次光谱大连接内存超额，改按分片复用。pytest 35 项通过。待核验全表分层、群体及三验。

# 2026-12-27 · v2.23 实验归档与统一入口

- 新增 v223-history、索引、分区读取、对照、三验防护、预算测试，更新恢复清单。旧六块加密区及运动已回读，直接向父表请求关系属性触发全连接及 45 GiB 溢写限制，改用验签原分桶，保留失败费用。
- P1 复核 1,045 提交、121 对定量效果。独立证据重建与 pytest tests/*v223*.py 29 项通过。普通桶生成中，运动桶 258,785 条身份一致。随后全表计数、冷读、三验。

# 2026-12-27 · v2.23 先导及协议

- 8bb48aa 核对 fetch/status/ls-remote、iris、showquota、sacct、队列。v223-submit、worker、pilot 和协议。正式入口与参考签名符合，普通账保留 2，条件账封存。先导最密块进度慢，限定密区内存并按块存证。

# 2026-12-27 · v2.22 位置与误差定版

- d55785a 后完成 lock scope/identity、eval、final open numerical audit 和 stable。更新 stellar_eval/final/identity/lock/repair_v222、复算脚本、公开表图、方法与报告。外测留夜索引转数组。自由星网有一分量消元不稳，逐源居中和缩放后重放 305+147，保留失败记录。
- A/B 四表 34,393 条，独立重放 1,789 条零失败。56 个候选块无合格 C，旧块正控 463。T 增益在最暗档区间跨零，覆盖和群体保护未通过，最终 J/W/E0。无全域生产。
- python3 -m py_compile、v222-choice/manifest/overview/tables、pytest 三组 18 项通过。13 笔分配共 0.032522 CPU 计费节点小时，GPU 0，无在途。暗端绝对群体零点未认证。按协议结束选型，无后续排队任务。

# 2026-12-27 · v2.22 配对与开发冻结

- b98916a 接续。iris、squeue、sacct -X、showquota、J 与旧账 SHA 核平。bc21678 预登记，bb9c6d2 固定 A/B 身份签名。v222-submit pilot、work、lock、stats、checks。stellar_*v222、v222-choice、tests/test_choice_v222。
- A/B 四组重放，四位置对照逐值一致。外区原封存表没有训练星系，回接原参考缓存。拼接后布尔数组转 object，修复类型并只补外区。早到的汇总任务缺 outside.json，保留前三表。
- 开发 T10 两档 P68 损失上界 7.08/7.24%，H 未过保护，锁 T 强对照。16 个定向测试通过。后续核查历史联合独立性、误差和数值例外并重放 J。

# 2026-12-27 · v2.21 复验与签名样本交付

- 6b47059 冻结后执行 stats +eval +inside +outside、final、pair、eval、final open J-*、ledger。stellar_eval/final/pair/release_v221、v221-manifest/tables、四组诊断与中文报告。B 外最暗 QSO 改善区间 −3.28% 至 47.88%。保留签发 J + W，34,393 条轨迹已在私有区单独输出。主入口不变。
- 配平分母按错索引，改沿行对齐。宽口径 8/18 场漏了旧网支持与时基约束，同批重读恢复原 7/15 场。实图差分一次略超阈值，先投影掉任意源位置再核对，保留两组数字。未因此调整选型。NGC 北差 J +1.219、T +1.094，不能认证绝对群体精度。
- 10 次分配含 2 次失败，共 0.023828 CPU 节点小时，GPU 0。1,789 轨独立重放，四份结果按签名核平。py_compile、pytest tests/test_choice_v221.py tests/test_matched_v220.py 12 项通过。四组 PNG/PDF 目检。无历史删除，未动正文。后续需真正独立暗星外参，当前停在选型。

# 2026-12-27 · v2.21 样本与选择冻结

- 从 38686b07 接续。查 iris、sacct、squeue、showquota，v221-submit pilot、lock、stats +dev、checks dev。签发 J SHA 核平。A 原 50,298 身份，B 增补 17,294。形态字符串误取中位导致第一次开发作业失败，改为只保留原标签。
- stellar_*v221、protocol_v221、v221-choice 和合成回归。开关与锚扰动分开。开发 T10 的三项改善下界均正，但对 T 的两档 P68 恶化上界 7.08%、7.24%，H 不启动。开发四个候选无一过全部保护，冻结 T 为强对照。后续只做旧区复验、B 评价、核验签发 J 与交付。

# 2026-12-27 · v2.20 同源校准核验完成

- 冻结后 36 块、11,271 条目标、278,017 次位置、24 行。stellar_final/checks/pair_v220、v220-tables/release、报告、方法和四图。执行 work eval、stats eval、final train/eval、checks、pair、v220-ledger。final train 首次缺 sys，补齐后成功。无项目 r 的留出星系单列，不把空分档当实测。
- 开发与评价累计 17,099 条 J/T 与协方差核平。自由运动注入合格，外部失配梯度约 0.896。星网在亮星留夜位置有改善，额外场均与暗端收益不确证。原 J + W 保持不变。累计 CPU 0.030237 含 3 次失败，GPU 0，签发摘要不变。
- py_compile、pytest tests/*v219.py tests/*v220.py 30 项通过，复绘 PNG/PDF。小于五源单元只公开分母。待作者核阅，不启动生产。

# 2026-12-27 · v2.20 配对开发验收

- 任务为只读位置分解和三项替换。stellar_work、stellar_stats、v220-submit 和 test_matched；执行 pilot、lock、work train/dev、stats dev。
- 历史 J/T 核对 5,828 条，最大分量差 <7e−14，协方差差 <1e−12。修正等价性检测矩阵缩并轴、归档路径变量及 175 条隐藏外表标签的绝对值/残差核对。pytest v220 通过 6 项。
- 评价前固定 24 行。恒星联合 k 的开发 g 沿天顶绝对斜率变化区间跨零，r/z 减小。共同亮度域 APO/r 东斜率 2.76→3.67，星等项不能全盘采用。自由恒星网的留出位置有收益但暗 QSO 未稳定。全部照协议进入同源诊断，无自动替换。下一步固定评价和注入。

# 2026-12-27 · v2.19 定稿

- 目标为唯一正式 J、群体共同误差、固定 T 终验。新增 docs/method_v219.md、reports/experiment_A_v2.19_release_review.md、v219 系列汇总、图件和验收脚本。
- final audit 的相机支持表把分组键移入索引后丢失 origin 列。保留列，增加缺支持回归测试。复用已写的历史与误差表，仅补 camera，随后只执行一次 open。图 40 修正数量格式与超界分位标识。
- 新身份 39 块，40,994 轨迹。17 场 10 人 QSO 均值 RMS 2.865→2.072，22–23 等 T 东中位 −0.621。加入 v2.9–12 后双端全新为零。按 J + W 定稿，结束 T 替换与 Gaia 差分，不做全域生产。
- v219-ledger、py_compile、pytest tests/*v21[6789]*.py（83 项）、v219-decision、v219-proof，7 组图与指南例子已核。CPU 0.082283 含失败，GPU 0，普通账余 6.281313。入口 SHA 不变。更新私有清单，释放 0。
- 下一步为作者按换数表收尾。缺 COSMOS 实际逐星真值、第二个独立星团及 v2.11 独立稿，未改正文。

# 2026-12-27 · v2.19 盲期

- 39 块元数据封存，核对历史检测和角色，隔离 40,994 条。两主档整轨新 QSO 49、43，按既有宽度模拟不足。只补 v2.9–12 同组敏感性，不换样本。
- v219-submit 的 seal、fresh、check、batch 成功。核对 226,500 条 J，四批 357,983 条轨迹重放点值与两轴误差差 0。Gaia 曝光差分未改善外部位置。新增版本化 P0–3 模块，py_compile 与 pytest tests/*v219*.py 22 通过。
- 上限守卫补充 premium 上界和首批限制，现场无 premium。等待经验表及一次固定代码开封。

# 2026-12-27 · v2.19 终验隔离

- 从 bb3d50e 核查 git、J 入口摘要、iris、squeue、sacct -X 与配额。新增独立提交器及 stellar_seal_v219，冻结 docs/protocol_v219.md。
- CPU 上限 0.80，目标 0.45，条件池不动。先按身份、足迹和观测条件取独立机会，不读新残差。下一步核验 P0–P2 后完成一次终验。

# 2026-12-27 · v2.18 验收与决策

- Slurm run 复现旧 T 180,029 条，新增 177,954 条，所有历史点估计、二维协方差差值 0。追加 QSO 两档 P68 改善 8.89%、0.80%。双侧 22.5–23 等 HLC 889 星北差 +2.69 mas/yr。
- 同夜和异夜差分的底噪估计都在零边界。追加 scores 只读残差表固定星和波段，异带同夜差更窄，但不能解释为全额夜公共项。F/N 覆盖未通过，不签发 T。
- Slurm 母分配合计 CPU 0.108767，GPU 0，无在途。复核 v2.12/release.json 签名不变，无全域处理和删除。
- 更新实验报告、方法、科学表、图注和长期记录。py_compile、pytest tests/*v21[678]*.py 60 通过，v218-proof.py 核对输入、输出、图件与资源。后续关注曝光内公共误差和真正独立的暗端恒星参照。

# 2026-12-27 · 外表深度与误差检验

- Slurm fresh 完成，36 块共 8,003,402 条位置，缺失 0。既有配对外表中 GPS1+ 无 r≥23，HLC 在 23–23.5 只有两条。新增块主表该档匹配在外表均更亮。
- stellar_*_v218、tests 与 docs/method_v218.md 实现冻结影响回放、整组留出、亮星训练、协方差和外表配对。py_compile 与 pytest tests/*v218*.py 16 项通过，含协方差交叉项及同夜隔离。
- 第二次共享分配执行 run。下一步核对签名、训练外覆盖和暗端支持。

# 2026-12-27 · 固定 T 的验证设计

- git status、fetch、log 与记录确认 f7df2f6 同步。squeue、iris、showquota 和 release 签名检查通过。无在途，CPU 可用约 120.4，PScratch 15.18 TiB / 20 TiB。
- docs/protocol_v218.md 和 v218-* 限 CPU 0.45 计费节点小时，GPU 0。训练只用旧开发亮星，预选新区域只用支持与外表星等。无删除，J 和 T 固定。
- 下一步核对轨迹复现、按组留出、严谨分开恒星外表差与绝对零点。

# 2026-12-26 · v2.17 独立复查与交付

- 运行 Slurm fresh、field、fit、final。v217 汇总、三组图及 experiment_A_v2.17_anchored_local 报告覆盖 188,464 条试验轨迹、4,648 个边界样本与 44 个新来源块。接缝与小尺度相关通过，零点区间和覆盖未通过。保持生产 J。
- stellar_final_v217 核对不同身份和检测。46,030 个留出星系身份与参考索引交集为零，开发、复查、新批与旧训练共用检测分别影响 2、3、2 个。去除后只读复查，结论不变。历史未删。
- py_compile、pytest、v217-tables、v217-verify，检查图件和文档链接。sacct 与 squeue 核实 CPU 0.129861、GPU 0，无在途。复核 v2.12 发布摘要一致。下一步优先条件误差与暗端独立恒星，未授权全域重算。

# 2026-12-26 · v2.17 新测量与配对实现

- stellar_fresh_v217 完成 44 块、4,529,273 条缓存测量，L 的 7,715 组中 688 组末步大于 0.1 mas。保留全部，另作稳定性分层。
- stellar_field、edges、fit、check、scores 与 v216 统计接口实现按完整静止轨迹扣除 J、固定球面节点、核支持、48 次同步抽样、配对自举和边界试验。详见 docs/method_v217.md。
- python3 -m py_compile 加 pytest v213–217 相关 62 项通过。旧天区已读出，另报重用观测与试验的有效独立性。后续检查真值身份、覆盖和零点。

# 2026-12-26 · v2.17 J 锚定局部残差检验预登记

- 从 a22a9dc 恢复历史。git fetch、squeue、sacct、iris、showquota 与生产 J 签名核对，未发现冲突。只读历史和生产。
- docs/protocol_v217.md 冻结 T、接缝及空间判据。v217-submit、worker 与 stellar_fresh_v217 复用预选及实际曝光夜，旧 136 块保留为诊断。
- 已运行 py_compile 和小样本选择检查。普通区和 S82 先锁档，再做 J/L/T 同测量比较。CPU 预算 0.60 计费节点小时，含终验预留 0.06。

# 2026-12-26 · v2.16 同源终验与交付

- 解决三架锚星路径读列缺少 observation_time 的错误。stellar_solve_v216 先校验旧签名和结果，再复用已完成的纯星系分片。失败分配与后续补跑都进入 v216_ledger。
- stellar_finish、diagnosis、final、proof 与 v216 图表脚本完成早晚传播、参考边界、角相关、误差、三架和 NGC 5466 读出。整扫描 / 整夜十折仅重估底噪。预排序的历史夜标签与日期类型不同，已披露，最终按相同实际标签复核，无双端新样本。
- 新样本 21–23 等 QQ 和 Q×星系共同项下降。L 暗档北偏、接缝及覆盖不合格。NGC 5466 亮暗差变化 −0.042 [−0.116,+0.016] mas/yr。保留 J，不再扩展本轮模型。
- py_compile、pytest v213–216 相关 41 项通过，v216-verify.py 核对汇总签名及 8 对图。J 原签名及 128,683 条小范围查询通过。sacct、squeue、iris、showquota 终核 CPU 0.377986，GPU 0，无在途。私有盘点交付，零删除。
- 详见[阶段报告](reports/experiment_A_v2.16_local_frame.md)。若有后续，只在独立组与统一边界约束下检验，不重用本批作盲测。

# 2026-12-26 · v2.16 开工、取样及盲读登记

- git status/fetch/log、iris、sacct、squeue、showquota、df、worktree 核对 v2.15 和 J。两端只读盘点，先交私有清单。无删除，GPU 不申请。
- 新增 v216 提交账本、观测抽取、协议、P0–P3 程序和测试。复用 v2.15 网络及 J 测量，旧求解器只加可选迭代记录。光度预选保留 NGC 5466，新 GPS1+ 区块为 0。
- py_compile 与 pytest 合成测试通过。共享交互队列有并发限制，撤回未分配的后备任务，在同一分配内并行开展参考与边界对照。待核对实际逐值重放与独立读出。

# 2026-12-26 · v2.15 终验

- stellar_network_v215 的 DuckDB 别名 ref 解析失败，改用 selected_key 并加回归测试。复用两先导和 80 块缓存，26 个网络分片、175 个拟合分片完成。生产回放 68,382 个目标。sacct/iris/sha256sum 终账 0.388394 个计费 CPU 节点小时，GPU 0。包含失败和补核。无在途。
- stellar_control_v215 复核发现 QSO 绝对平面坐标先旋转再去中心会扭曲残差，改为同源平面先去中心。先前方向结果作废，PM 和 Gaia 绝对残差不受影响。v215-export、v215-tables、stellar_figures_v215、reports 和项目入口更新。
- py_compile、pytest、配对区间、图件与签名核查。局部 J 降低 QSO P68 但覆盖不合格，i 恒星位置改善未转为暗星自行收益。保留 J。下一次只用新观测组合检验网络边界和误差；本次样本已披露。

# 2026-12-26 · v2.15 同源重拟合与读出

- 扩展入口共 80 个新来源块，首段两块复用，未读出目标残差。补齐 stellar_factorial/readout/figures_v215、参考分量分片及最后一步变化诊断，按完整轨迹锁定交集和四分之一支持子集。
- py_compile 和 pytest v213–215 共 18 项通过，含合成星系图、点源分支、配对覆盖与 i 开关一致性。下一步在 Slurm 重放生产 J、核实局部参考支持与外部检验，成功分片按签名续接。

# 2026-12-26 · v2.15 冻结效应分解

- 比较独立重加权的局部 J、同网 G 和仅 DECam i 点源 D。新增 protocol_v215、stellar_intake/network_v215 和 v214 提交脚本阶段分账，stellar_frames_v213 可显式控制迭代。v2.12 J 只读。
- git fetch、squeue、iris、showquota、py_compile、pytest（v213–215 共 15 项通过）。首轮预选只命中两个 HLC 块，reference_intake_v26 训练元数据约 1/256。按含留出元数据补选，解算仍限 active；按签名复用首轮访问。
- 下一步核对生产修正重放、固定身份分母、三种参考条件的同源反事实和终账。

# 2026-12-26 · v2.14 终验和交付

- 686f1b0 锁定读出。Slurm close 收齐 616 个分片，235,004 个 J 重放最大归一化差 1.28e−8。仅三条 HLC 轨迹触及慢组，均不在暗档。亮端架差大幅下降，HLC 并集北偏按早晚分组仍超过容差。保留 J。
- stellar_figures_v214、v214-tables、reports、PROJECT_CONTEXT、PLAN、current_task。运行 py_compile、pytest、v214-tables、stellar_figures_v214，检查六组 PDF/PNG 及签名。标签离开赤道；留出星系无统一 r，位置图改用观测色。
- sacct、iris、showquota 和独立工作区清单核验。CPU 1.500599、GPU 0.001389 计费节点小时，包含失败和终止，无在途、无清理。主表及论文不改。下一步仅在另行决定后安排新验证。

# 2026-12-26 · 并集数值敏感性

- 初解最大分量 99 分位步长仅 5.66e−5 mas，单一慢组仍需独立标识。终验前补入 docs/protocol_v214.md，stellar_close/final_v214 在全体之外另列剔除接触该组的完整轨迹，G/A/H 原样。py_compile、pytest 13 项通过。继续检查实测差异。

# 2026-12-25 · v2.14 终验读出

- G/A/H 的 18 个连通分量合并，最大末步 0.01481 mas。半节点仅继续联合图单一未收敛部分，原排队整节点在分配前取消。脚本 v214-submit/worker 增加交互分配账本。
- stellar_final/figures_v214 和 v214-tables 按真实联合多历元限定 Xiao，静止类与 Gaia 分开。新增来源块不确定度、无色/单类组分母、方向斜率和亮度域。py_compile 和 pytest tests/test_stellar_v21{3,4}.py 共 13 项通过。下一步以锁定签名从 J 全成员验证，不变更响应。

# 2026-12-25 · v2.14 稠密分量和单类组

- 109 块，三架共用最大分量 8,132 组，联合扩展后 14,766 组。读入实际 570 组与 48 实现比较，显式 Schur 与矩阵自由迭代的最大位置和抽样差 1.34e−8 / 7.46e−9 mas。按输入、算子与文件 SHA 接续分片。
- 直接稠密求解慢，同一分配用空闲核跑稀疏乘法。开启 OpenMP 后 fork 等待，核验完用新进程。并集两分量末组仅一种参考，原 bincount RHS 短于全组数组，单测复现后显式留零并补齐。72 个分片形成后停止重复慢解。65 轮仍有一个组步长 0.427 mas，单独续验其分量，保留早期签名。
- stellar_cg/graph/close/final_v214、stellar_frames_v213、tests/test_stellar_v214。py_compile、pytest tests/test_stellar_v21{3,4}.py 共 12 项通过。无历史删除，未切换 J。

# 2026-12-25 · v2.14 受控开关与扩样

- 核查 v2.13 组差规范。stellar_graph/switch/terms_v214 在固定终权下做局部参考图响应，额外 APO 恒星 k 关闭后北移仍约 +0.821 mas/yr。保留星系类间天顶常数试验，不动生产。
- 首次补锚碰到失效 Gaia CSV 链接，按本地 DR3 重新接入。极短弧位置远离来源，造成两个块大量分片读取。扩样已完成 109 块和 43,927,076 次位置。磁盘接近软额，按源签名保存缓存、只读两端清单，不动历史文件。
- Python 编译、历史和新增测试共 10 项通过。下一步用三架共同组和含单类组的联合图分别签发局部结果，核查旧身份隔离和 J 复现。

# 2026-12-25 · v2.14 开工和历史回放

- 从 4c07bbc 恢复，用 iris、squeue、sacct -X、showquota、lfs quota 核账。按 docs/protocol_v214.md 冻结比较。只读检查，旧输出未清理。分池独立限额和私有清单见 scripts/v214-submit.py、stellar_audit_v214。
- 单卡共享与同输入 CPU 的双精度算子比较见 v214_bench.json。传输抵消收益。初筛识别原始仪器代码，修复弱带映射。修正调度器读取历史时限覆盖新参数的问题，排队中恢复回放为 7 分钟。
- stellar_replay_v214 复现 137 块、19 个星系图规范。G 最大 PM 重放差 4.3e-14。亮星北向中位数之差 +0.855，差值中位 +0.831，影响矩阵预测 +0.835 mas/yr。尚不能归因于 DCR。py_compile 与 pytest tests/test_stellar_v21{3,4}.py 共 8 项通过。平面平移改变局部 ICRS 基向量，在测试尺度保留 1e-8 容差。
- 下一步做固定终权干预、实际参考重解和独立暗星验证，保持 J。

# 2026-12-13 · v2.13 局部验证

- 63111627 重复读取早端测光耗时过高，停止并改用签发色支持。63111937 完成 4,264 个完整修订身份的测光核查和 43,451 个目标的固定架归因。13 个父作业总计 0.673889 CPU 节点小时，无预留。
- py_compile、pytest（v2.12/v2.13 共 14 项）、v213-tables、stellar_figures_v213、v213-account --terminal。检查 PNG、配对统计与权限。结论见[报告](reports/experiment_A_v2.13_stellar_calibration.md)。保留 J，不做全域派发。
- 63111428 重拟合 137 个比较分片，63111493 在固定成员下回读 C0/J/G/A/H。70,347 个有 J 值的对象最大归一化差 1.74e-8。未改身份、生产目录或论文。
- 63111163 写出匹配静态项后，原生归档的通配读取超时。改为只开入选块的运动修订文件。保留已完成的静态表。
- 63110962 锁定颜色模型。63111061 启动缺少 Path，修正后 63111122 十步试解仍有约 40 mas 末步变化，撤回待运行的 63111239；63111262 强连接组固定常数，允许 65 步，三路 19 个子图末步均 <0.015 mas。
- 从 80abbf5 恢复，核对 J 凭据 83bcffaa、账本和只读依赖。按 docs/protocol_v213.md 预选 137 块。Slurm 63110558、63110741、63110843 完成 inventory/data/phot。先重接实际 active 图、J owners 与 DR3 协方差，再按身份抽取，避免沿用稀薄旧训练缓存。
- py_compile 通过。终验前固定条件和保护项。

# 2026-12-13 · v2.12 J delivered

- 63108801 verified all buckets and variance support. 63108980 confirmed the fixed QSO field with production PM (1.3294 → 1.0180). 63108983 compared identical held galaxies. DuckDB's matched predicate in a SEMI join selected a nested loop. Stopped 63108981, demonstrated hash semijoin equality, prefiltered the stellar keys and completed 63109027 in 70 s. No model, membership or position matching changes.
- 63109056 completed the live master aggregate check in 20m21s. 902,921,192 records, 518,647,598 finite, 258,785 motion revisions, zero entry violations. Receipt 83bcffaa. No active reservations. 45 Slurm parents, 0.541111 regular + 13.699167 conditional billed CPU node-hours, including failed work.
- Ran v212-collect.py, v212-account.py --terminal, unified_figures_v212, v212-tables.py, py_compile, focused pytest and public file checks. Signed [release](results/summary/v212_release.json), [report](reports/experiment_A_v2.12_unified_calibration.md), [tables](reports/v212_science_tables.md), [14 panels](reports/v212_figure_facts.md). No manuscript changes. Limits include weak z transfer, different-instrument extrapolation, north sign reversal and short arcs. Preserve all external dependencies.

# 2026-12-13 · v2.12 full refit receipts

- All 18,104 state receipts present. 518,647,598 updated PMs, 6,494,659,937 retained visits, including the 258,785 motion revisions. First-member-set C0 replay per processing slice within 7.77e−8 normalized discrepancy. 221 flagged covariance roundoff cases.
- 63107718 timed out opening repeated SDSS files for motion colours. Sorted and chunked the exact detection IDs with signed photometry cache. 63108418 complete. After 63107890 OOM, split the largest origin and limited workers. Retained signed outputs from partial jobs. Cancelled the slow last repeat_rich attempt after all other dense slices closed. Read SDSS fields once and finished 159,981 rows in 63108797. Cost includes partial runs.
- Updated unified_sources, unified_closure, unified_science and tests. Ran py_compile and pytest tests/test_{unified_v212,closure_v210,final_v211}.py (18 passed). 63108801 checks SHA, ownership, held roles, variance and narrow readout. Next compare the locked sample against the actual final state, audit boundary changes, read all modes and sign only after full closure.

# 2026-12-13 · v2.12 final frame, signed refits underway

- Ran unified_reference_v212 point, draw and final (63104581). Four components with 48 paired realizations each. Largest departure from the development response 23.526 mas in a group with 13 reference visits. Controls 63107705, 63107981. Replaced a pending, unbilled shared request after 103 minutes. See [terms and support](reports/v212_terms.md).
- Pilot 63104651. Probe 63107819 traced empty colour joins to object dtype. Keep missing values numeric. Reuse indexed selection of the exact same physical IDs, cache SDSS fields, dispatch 5 normal, 2 dense and 2 large partitions plus retained motion job. Small float64 Cholesky failures isolated. For those failed fits only, bound loss of precision by a correlation-scale eigentest, preserve the four variances, record the flag. No PM change from the numerical guard.
- py_compile and pytest tests/test_{unified_v212,closure_v210,final_v211}.py passed. Ran scripts/v212-terms.py and unified_figures_v212 directions. Reviewed directional density panels. Conditional usage 6.690 h mid-run. Next check all outstanding shards, both kernel receipts and the amended IDs before release.

# 2026-12-13 · v2.12 adopted J, production in progress

- 63104151 finished 960 origins and 146,319 unseen identities. 63104376/63104499 cross-class and within-band tests; 63104346 fresh paired PM and cross-night validation. 0.3975 regular CPU node-hours including failed replay. Lock SHA starts 7aaa4eaf. Pooled field 1.3294→1.0155, zenith 15.45→1.49. 22–23 north sign reversal, weak z response and 12 independent supported time/group cases remain limitations.
- Started 63104546 and six dependent draw jobs, then reference assembly. 63104582 used unsupported DuckDB relation API; switched to connection.execute, smoke-tested, resumed 63104598. scripts/v212-collect.py decision and v212-account.py audited. 23 targeted tests passed, including common draw cancellation. Do not sign a new master until closure succeeds.

# 2026-12-13 · v2.12 prospective calibration

- Verified 7ba537d. Added unified_sample/model/develop/validate_v212 and opt-in design callbacks. Original signed branch preserved. Slurm 63104151 for 960 unused origins. Historical replay 63104237 failed the 4-value check with a different row selection. Restored exact signed ordering, redshifts and independent-night support. 63104280 recovered all four values, closure 2.1e-13 mas. Free-motion test on 46,906 core visits.
- Locked J before readout on the strength of within-cell colour and magnitude slopes and transfer checks. py_compile and pytest on v212/211/210/29 passed 22 tests. Next check fresh independent endpoint and price conditional production.

# 2026-12-13 · v2.11 signed readout

- From 46d5318, ran final_pairs, panels, release, budget, support and overlap modules under Slurm. Rehashed 33 signed projections. All 902,921,192 owners retained, 518,647,598 finite, 270,734,238 main joint. Other-night motion of the comparison position explains the transverse miss. C0 retained.
- v211-collect.py, v211-account.py --terminal, v211-facts.py, final_figures_v211. Verified strict joint controls and external input composition, freshly aggregated doubled bins and both native axes. Preserved 16 PDF/PNG sets plus previous unchanged maps. Removed only a verified staging copy and ten empty terminal spill directories.
- Final py_compile and 19 targeted pytest checks passed. Verified 25 aggregate hashes, plot pairs and report links. Ten parent jobs, 0.493889 new billed hours. Updated release access, science report, term/figure tables and project entry points. See PLAN.md for remaining transfer and time-support limitations. No manuscript edits.

# 2026-12-13 · v2.11 coupled test

- Verified 145121a and the previous ledger. Locked docs/protocol_v211.md. Slurm 63101390, 63101415, 63101527, 63101535 ran final_sample/model/external/trial_v211 with cached graph responses and original physical members.
- 1,152 fresh origins, 145,281 QSO, maximum control PM discrepancy 1.89e-13 mas/yr. DECam g/r/z improved paired field and PM protections. Transverse RMS rose 0.893 mas/mag versus 0.5 allowed. Retain decision and trace other-night contributions.
- py_compile, pytest tests/test_final_v211.py tests/test_closure_v210.py tests/test_chromatic_v29.py (19 passed). Next verify strict pair readout and owner hashes, finish charts, account and release.

# 2026-12-13 · v2.10 closure and delivery

- Completed four-component response, locked development selection, 103,746 fresh QSO, paired inference, signed master access and all-modes SDSS geometry. Sources in src/deep_pm/closure_*_v210.py, scripts/v210-*.py, tests/test_closure_v210.py. Retain C0. Trial bias field 1.50969 → 1.13314 mas/yr, transverse protection missed.
- 63098396 stopped on duplicate boundary claims. 63098465 joined the actual owner before diagnostics. 63098530 validated all 902,921,192 reads and 518,647,598 finite solutions. 63098528 exposed sparse 1/64 holdouts. 63098658 read complete holdouts for the same two native windows only.
- v210-collect.py allowlist, v210-account.py --terminal and v210-facts.py verified 16 terminal parent jobs including three failures, 1.203333 new billed hours, 20 public dependency hashes and 15 PNG/PDF pairs. Conditional budget untouched. py_compile and pytest tests/test_chromatic_v29.py tests/test_closure_v210.py passed (15).
- Updated README, task, context, AGENTS, PLAN, method, [report](reports/experiment_A_v2.10_chromatic_closure.md), response and figure tables. Preserve parent graph, signatures, trial support, all negative results. Future work needs independent star transfer evidence. No paper edits.

# 2026-12-13 · v2.10 pre-registration and inputs

- Verified bfb92a0 and the v2.9 live ledger. Locked docs/chromatic_protocol_v210.md before collecting visits. No change to the historical decision or adopted HPM relations.
- Added closure_sample/phot/scope/schur/reference/model/readout_v210, opt-in v29 design extensions, allocation ledger. Slurm 63097942 selected 103,746 fresh QSO. 63097995 stopped on changed optional CSV. 63098046 used original DR17 photometry when signatures failed. 63098023 stopped on a reserved SQL identifier. 63098059 resumed signed partitions.
- python3 -m py_compile and targeted pytest on frozen gauge, wrap and zenith signs. Next verify graph response, development ranking, paired confirmation and geographic readout.

# 2026-12-13 · v2.9 release and science figures

- Signed delivery 63080325 complete. Verified 902,921,192 identities, 518,647,598 finite PMs and the pilot-support join. Retain C0. Changes are due to adopted motion revisions. The faintest QSO bin reverses sign when all modes are included.
- Updated chromatic_atlas_v29, optional map and variance layouts, scripts/v29-facts.py, access docs, current context and report. Checked approved aggregates via v29-collect.py and v29-account.py --terminal. Additional 4.057222 billed hours, no conditional use.
- python3 -m py_compile, targeted pytest (16 passed), v29-facts.py and 22 PDF/PNG pairs checked. Manuscript unchanged. Preserve the fixed decision and use the mode-specific facts for interpretation.

# 2026-12-13 · independent ownership and same-master readout

- 63078994 coalesced 18,110 origins and 821 testable expanded control trials. 63079069 verified 3,247 native origins. 3,843 new physical trajectories across routes, 10,059 additional previous IDs. Both control gates passed. 63079402 verified and removed 2,699 exact CSV copies (76,727,808,000 allocated bytes).
- 63079388 held and archive checks completed. 63079384 full readback 902,921,192 rows. 63080325 final errors and publication checks depend on these successful jobs. First submission including an already terminal dependency was rejected before allocation, removed that dependency after checking its receipt.
- Added explicit pilot applicability metadata and signed release checks in chromatic_stage_v29, updated held comparison in chromatic_atlas_v29. scripts/v29-facts.py checks v2.8 and v2.9 digests and constructs the numerical changes table. py_compile, pytest tests/test_chromatic_v29.py (10 passed). Next check delivery and exported files.

# 2026-12-12 · retain C0 after independent robust refits

- 63078611 reused locked paired outputs. Signed lower-median field improvement 0.0992077, upper difference −0.0067186 mas/yr. All other gates passed. Keep C0, no conditional hours. Ten unknown night labels share a multiplier. Sensitivity in 63078736 gives 0.102289 using even-sample midpoints. No decision change.
- 63078736/63078737 and 63079186 completed HLC/GPS1+, standardized sky contrasts, partial responses and figures. Verified public SHA exports, reviewed PNGs. Added factual report and linked aggregate evidence. No manuscript edits.
- Four Slurm workers 63078966/967/972/977 completed controls for 18,110 origins. Next coalesce, verify native identities and sign one master after science readback.

# 2026-12-12 · lock the challenger before independent readout

- 63075197 completed 12/12 coefficient fits. Development field amplitudes (mas/yr) C0 1.5064, DCR 1.4055, static 1.5317, joint 1.5028, spatial 1.5102. Chose DCR, retained full-precision coefficient covariance and signed selection. 63075572 found 270,064 native-supported of 275,079 searchable DR3 holdouts.
- 63075798 failed before reading the paired data because NumPy starred subscripts require newer Python. Replaced by concatenate for Python 3.8. 63078346 reproduced 130,336 production PMs within 6.7e-13 mas/yr and checkpointed them. resample preflight rejected missing block labels, no comparison emitted.
- Documented common multiplier for unlabelled groups before 63078611 reused the same fits. Local py_compile and pytest tests/test_chromatic_v29.py (9 passed; thread executor in synthetic block test for macOS). No change to model or thresholds. Next complete paired validation.

# 2026-12-12 · ownership and independent transfer

- 63075197 signed the 13,563,765-visit intake before final ownership filtering. Of 392,199 claims, 392,144 live identities remain. Training/development/final QSO counts 186,770/75,038/111,978, plus 18,358 HLC or GPS1+ stars. DCR-only training has rank 11/11.
- Added chromatic_transfer_v29 for external PM differences and common-support sky comparisons, chromatic_atlas_v29, old-native collision guard, duplicate-range checks and aggregate allowlist. Two post-decision jobs 63076469/63076475 depend on 63075798. No tuning on those outputs.
- py_compile and targeted pytest (chromatic, v28 corridor, update and native closure) passed 14 tests. sacct via v29-account recorded 1.1064 new hours mid-run. Await held comparison before launching controls.

# 2026-12-12 · complete production-derived extraction

- Slurm 63074532 completed all 2,570 origins, 392,199 source claims before final owner check. 63075242 propagated DR3 five-parameter covariance to 144,462 TT positions of 7,200 bright stars. Three checked aggregate JSONs retrieved by scripts/v29-collect.py.
- Training and reserved final reader use a success dependency. Implemented the control extension, native opportunity and versioned closure/readback in chromatic_*_v29, with optional controls on the existing corridor and route-specific probabilities in control_gate. Existing fits and 1/16 control evidence remain fixed. No control expansion before a calibration decision.
- Checked with py_compile and local synthetic motion/closure tests. Production-side motion acceptance, verification and paper panels still require real Slurm receipts.

# 2026-12-12 · signed chromatic sample and galaxy projection

- Inventory 63074227 cancelled pending, no charge. Debug 63074462 verified C0, original release and 48 synchronized draws. Sample 63074532 registered 2,570 origins. DR3 bright comparison 63075242 uses the full covariance from the existing FITS mirror.
- chromatic_visits/model/galaxies/pilot/endpoints/decision/stars_v29 and tests. First galaxy projection (63074804) still moved by 3.09 at iteration limit. Preserved it and solved the normalized group Schur system (63075162). Maximum normalized correction below 1e-6, rank 11 on 481,468 repeat visits from 14,499 galaxies.
- py_compile and four targeted pytest checks passed. Training 63075197 depends on complete signed sample. Next check production reproduction before independent endpoints and motion controls.

# 2026-12-12 · reopen joint chromatic calibration

- Synced c0f5c88, preserved manuscript. New user task supersedes the colour freeze. Updated AGENTS, PLAN and docs/current_task, archived task and registered protocol.
- Checked parent sacct, ledger and quota. 81 allocations, 8.161352/24 regular hours used before inventory. Added chromatic_inventory_v29 and submitted 63074227 for signed C0 and support checks. Next verify receipt before extraction.

# 2026-12-12 — v2.8 scientific review and assistant manuscript draft

Reviewed science commit f4aaecac9132249feac98791d3d1bb8593521cc4, its implemented source/reference method, control/adoption logic, same-master aggregates, actual scientific figures and resource/cleanup receipts.

Findings: the single master includes 254,942 adopted motion updates and 518,650,953 finite PMs. The saved DCR endpoint is complete; C0 remains adopted because the faint-bin north-zero upper bound exceeds the registered limit, despite a positive median response. The SDSS zenith-magnitude result is specific to that tested form. Joint-QSO precision improves by 8.5–14.5% relative to Xiao2025, alongside residual north offsets and deepest-bin NSC-only limits.

The review identifies a tractable control-exposure limit for 300–1,000 mas/yr, external-star uncertainty interpretation, searchable versus native-fit-eligible opportunity semantics, a mixed survey-morphology diagnostic label, and two publication-figure refinements. These define one bounded final processing stage using the remaining recorded regular authorization.

Created the full assistant-authored manuscript draft (about 4,700 words), verified primary reference metadata, and an evidence/figure/editorial record. Codex is explicitly limited to processing, validation, factual tables and figures. Updated active task and project context to supersede completed historical requests.

Deliverables: reports/review_v28_20261212.md; docs/next_stage_v28_publication.md; paper/manuscript.md; paper/references.bib; paper/README.md.

This is a documentation and manuscript change. No NERSC jobs, source measurements, calibration fits, catalogue amendments or deletions were executed by this review. The reported 8.161352 regular node-hours and 919.45 GiB cleanup are from the completed Codex release receipts.

---

## 2026-12-12 · 采用主表与科学验收签发

- 63068286 复核全部变更身份在原窄索引的重叠，并从正式主表逐项核对固定键的状态与协方差。校验通过，签发一张表：902,927,408 行、518,650,953 个有限解。
- 同主表包含 13,583,730 个独立留出星系和 2,753,187 个光谱 QSO。联合多历元在最暗档相对 Xiao 的 P68 降低 10.3%；所有模式合并时 P68 反而较高。S82 中高速暗星恢复有增益，普通 GPS1+ 控制的收益较弱。独立读回、源类零点、轨迹及负结果见阶段报告。
- Slurm 全部父作业终态，新增 8.161352 小时、累计 53.894926，条件额度使用 0。原始和逐源产物在 PScratch；仅同步允许公开的分箱、报告及图。

## 2026-12-12 · 同一主表全域科学读回

- 63067020 完成 902,927,408 行的全域科学读回，保存同源光谱、留出星系、HLC、GPS1+、误差份额和实际时基分布。63067024 得到同一机会分母的留出 DR3 恢复统计。63066903 完成历史成员及真实历元轨迹图。
- 宽表验证查询为 16 个抽查身份产生临时溢写。在消耗更多空间前取消 63067035；核实终态、目录、文件模式、所有者、链接数和 inode 后清除 8 个临时文件，实收 247,783,575,552 字节。原主表与科学读回保持签名。验证改为检查全部变更身份的窄索引交集，再由主表按负键范围读取完整协方差。保留已完成检验并将剩余两项读回与签发共用一个 CPU 节点。

## 2026-12-12 · 跨块检测归属闭合

- 作业 63066397、63066399、63066400、63066409 完成 16,104 个采用候选来源的签名投影。63066615 在相同 512 个拟合分区复现候选集合，12,824 个跨块检测中没有超出预登记天测容差、质量或物理身份冲突。全域暂存 254,942 个解，保留 530,066 条被替换的旧身份别名。
- 两种提案路线的 50–100、100–300 mas/yr 档通过固定假关联灵敏度门槛。≥300 mas/yr 的档位不能把上界约束到 1%。独立验证、同主表读回与最终签发随后执行。
- 合成 DuckDB 端到端检验覆盖真实历元冲突、替代身份和纯形态差异。修正预检中识别的 SQL 保留字后，测试通过，失败的预检没有产生科学输出。

## 2026-12-12 · 高密度分片与同条件独立光谱诊断

## 2026-12-12 · 按原生字段核验多来源测量

- 恢复作业在真实分区 0 逐字节复现轨迹与负对照两个产物后，只补了 1,757 条假设；全域 512/512 分区闭合。随后 63059846 在重复检测整行不相等处停止，保留了原候选、原别名、全部物理组与来源表。
- 物理字段容差与形态歧义处理已在运动验收文档预登记。四个计算节点读取 16,104 个实际所需来源，每个来源保留独立签名及可复跑窄表。闭合程序按固定负对照上界复核去掉有冲突观测后的候选集。原主表继续可用。

## 2026-12-12 · 修复跨参考分量的拒用检测索引

- 四个节点重拟合 1,019,370 条实际与对照假设，511/512 个分区签收。旧程序给已被坏标志剔除的观测也查了另一分量的平移数组，触发索引越界。只对真实拟合索引应用平移；三项运动更新回归通过。恢复作业独立核对旧源码及输入签名，先重算一个有通过轨迹的真实分区并比较两个输出的 SHA，再续算缺失分区。

## 2026-12-12 · 全部登记身份的原生选择回放

- 63057668 从原测量、物理身份、参考图及源级测光重放 168,849 个身份，113,008 个逐个复现原有配对拟合资格。55,818 个位于源级星等范围外，23 个 r 不可用；787 个来源齐全。已更新中文报告中的独立 QSO 绝对零点、散布和尾部。

## 2026-12-12 · 全域运动检索闭合

- 18,110 份来源回执齐全。密区 2,699 份子回执保留 SHA；清理签收后的临时分段共 76,786,221,056 字节。真实单区的分段与整块检索逐值一致（1,937 条关系）。
- 全域归属作业 63054319 已开始，把重复观测与原主表成员回接。严格同源质量表的生成器已用前一版实际汇总验证，HLC 最暗档保留两次机会及小样本标记。

- 18,110 个来源中 18,105 个已有运动搜索回执。两份只有表头的真实输入经哈希核查后记为零；余下五个密区单文件大小为数 GiB 至 25.19 GiB，单个进程读最大块时同节点其余核已空闲。
- 新增 `dense_search_v28`，沿完整原始记录分段共用原球面检索和物理误差核。运行前核查整文件与分段 SHA，并要求在同批真实非空块上逐值复现原检测、竞争与分数；原有成功分片继续复用。
- 预选 64 个天区检验 QSO 与独立星系的条件交集。47,079 条 QSO 留出观测中仅 48 条通过同物理组、位置、颜色、seeing、星等共同支持。APO r 天顶向残差差异随夜变化，限制向暗星的传递。

## 2026-12-12 · 完成历史输入恢复与运动标签逐检测核对

- 作业 63053941 恢复 577 份增量成员表，逐份比对原始 SHA，含本次补跑的 16 份。独立目录保留签名拟合结果；原主目录不受影响。
- 2,515 条归档轨迹核对到 2,207 个已有唯一源。2,205 个有限解仅 77 个达到实测 50 mas/yr，其中 67 个二维显著性达到 5。已完成 12 个先导来源的检测竞争与校验，全域采用数待完整署名。
- 已实现受观测机会约束的亮端留出、最终归属回接、实际历元轨迹与视差敏感度读出。合成零视差轨迹覆盖 15 年，季节删组与已知斜率一致。四项针对性测试通过。

## 2026-12-12 · 已闭合的暗端校准决定

- 全部 787 个物理来源、339,024 条模型记录已复原并核验。首次得到按原规则独立留出的两档 QSO（5,142 / 3,367）。平均北向绝对零点变化 −0.293 mas/yr，但 22–23 等的扫描抽样上界 +0.273 超过 +0.10。
- 额外 SDSS r 星等项在 33 个独立扫描上的斜率为 −1.79 ± 0.92 mas/mag。保留质量修复的无色项 C0。本轮无全域校准重放；条件 24 节点小时继续封存。全域高自行竞争、身份、读回与签发继续。[科学结果](reports/experiment_A_v2.8_calibration_and_motion.md)

## 2026-12-12 · 全域运动提案和 DCR 分片恢复

- 18,110 个来源提取 2,872,408 个地基运动提案。12 个先导块全部完成；四个互斥全域分区已提交。提案数与接受的唯一源数分开。
- 旧 DCR 拟合函数覆盖增量输入路径。561 个历史非空分片和本轮 16 个结果均在增量位置找到并复制至独立目录，逐份 SHA 与各自拟合回执一致。原有 208 个非空、2 个空分片照用；577 个边界输入的原始 SHA 均通过。恢复原始增量成员与核查发布依赖并行推进。
- 已冻结高自行竞争、完整年份留出与负对照标准；按 Slurm 独占节点最坏成本预约。基线继续使用正式签发的主表。

## 2026-12-12 · 批准全域运动与颜色阶段

- 用户批准常规 24.0、仅新校准通过独立验收时额外 24.0 计费节点小时。累计上限 93.75。历史发布与完整科学分母保留。DCR 续算单列新目录，核对并复用冻结父样本和已签名分片。

## 2026-12-12 · 全域运动与颜色阶段：存储清理和计费核对

- 从 fb403b7 快进，核对发布指针、归属签名、DuckDB 视图、参考及抽样、外部验证和 DCR/HPM 实际路径。用 `squeue`、`sacct -X`、`lfs quota` 和文件元数据核实终态及用量。14 个经验证的单链接旧文件已删除，回收 617.17 GiB，受保护元数据前后相同。
- 消费端 HPM 文件有 564 行、成员字段和匹配回执；旧 label-only 文件为零行。已准备只读 DCR 分母审计，通过合成样本丢失暗档及配对不一致的回归。源级真实端点待计算。
- 188 个父分配实际 45.733574/45.75 小时。本轮清理新增零计费。常规 24 小时、独立验证通过时另 24 小时已一次核价并请求授权。等待授权后提交 DCR 与运动先导，保留成功分片直至最终交付。[资源和清理记录](reports/v28_storage_and_resource_plan.md)

## 2026-12-12 — Scientific review and integrated next-stage handoff

Reviewed the completed v2.7 science head b0ea1fc5f9ba93094310e4bc66386bb797c091de: final release/closure/science/area/resource receipts, production and final-DCR implementation, target policy, method/schema, existing motion evidence and paper figures. Added a systematic scientific review, implemented correction/sample inventory, complete execution task and assistant-owned paper plan.

Key conclusions: the complete broad master and full-footprint evaluation are delivered; faint joint QSO P68 improves by approximately 8.5–14.5% over Xiao2025, while source-class declination zero points persist. Production subtracts achromatic group offsets; added DCR/colour/magnitude terms remain outside the adopted base. The saved final DCR experiment needs a denominator trace before its PM efficacy can be interpreted. Existing bounded-motion provenance requires trajectory-to-master verification and systematic footprint extension.

Updated current instructions for the user's new HPM inclusion and obsolete-project-output cleanup authorization. Protected the distinction between old directory names and live release dependencies. Recorded the effectively exhausted 45.73357421875/45.75 node-hour allowance and a single priced extension for the integrated next stage.

This handoff changes documentation only. It runs no NERSC science jobs and deletes no NERSC files. Storage recovery and motion/calibration processing are assigned to the authorized Codex stage.

[Review](reports/review_20261212.md) · [Task](docs/next_stage_20261212.md) · [Method/samples](docs/current_method_and_samples.md) · [Paper plan](docs/paper_plan_20261212.md)

---

## 2026-12-11 · v2.7 全域科学图与主表发布

- 63013763 从 32 个私有签名科学投影分区完成全域 QSO、留出星系、HLC/GPS1+ 和方差读出。科学汇总在末尾重复数据库散列的 Slurm 时限前保存。发布元数据复用该作业已核实的完整数据库 SHA，检查科学和面积回执绑定与数据库元数据。唯一主表 903,202,532 源、518,854,970 有限自行，18,110 来源全部齐备。
- 完成 12 组论文图、每组 PDF 与 300 dpi PNG；检查实际像素支持、RA 几何、独立收益色条、星等及样本分母。图件、统计和发布回执按 SHA 校核。实际 45.733574／45.75 节点小时，所有本阶段父分配已结算。40 项定向测试通过。全域验证及最暗端限制见[报告](reports/experiment_A_v2.7_integrated_production.md)。

## 2026-12-11 · v2.7 正式来源继续生产

- 63006528 完成 18,110 来源的唯一归属、参考角色、检测唯一性及足迹回执。科学读回重复连接宽表产生约 600 GiB 临时数据，保留已验收主表和面积回执，并从同一主表分组投影科学字段。逐值对照及 39 项定向测试通过。63013763 在余额内安排 61 分钟继续科学验证与发布，不重拟合逐源结果。

- 63000228 的源签名核验完成。单一物理身份索引到 445 GiB 内存边界，在 1,733 秒内未完成索引检查点，取消后保留该尝试目录。63006528 改用物理 ID 前缀分区与逐分区落盘，复用全部来源。排序、冲突处置及可恢复性回归通过，定向 38 项通过。新分配 180 分钟在累计 45.75 小时以内。

- 两个独立分配均成功。63000219 用 2,527 秒完成 420 个常规块，63000217 用 4,578 秒完成 25.19 GiB 极密块。已核对 18,110 个回执身份和登记清单完全相同，未新增或缺失身份。63000228 的依赖已满足，继续全域归属和科学读回。

- 用户确认增加 3.75 个节点小时，累计 45.75。剩余极密块独立用 150 分钟，其他 420 块并行用 75 分钟。两批分别提交 63000217、63000219。63000228 仅在两者成功后执行全域归属、独立验证及发布检查。两小时交付预留维持。

- 62993874 实计 7202 秒并到时，新增 50 块，现有 17,689／18,110 签名。三块重区成功，最大 25.19 GiB 块的两个临时文件均缺完整 Parquet 文件尾。带父依赖的 62993959 未分配节点并取消。已执行父账本重算和终态清单签发，实际累计 39.982463／42。剩余 1 个极密块与 420 个常规块可互斥排程，提出 150＋75 分钟的补产额度。

- 用户批准已核价的额外 2.0 个计费 CPU 节点小时，总额 42。62993874 登记 471 个未完成来源，按输入大小并行打包，复用全部签名一致的成功来源。终验保留至少 2 小时，62993959 依赖补跑成功后进行全域归属和科学验收。
- 全域归属按检测哈希桶保存冲突账本。唯一性校验复用桶内已枚举的跨源重复、同主张重复及密集竞争记录，免于对每个桶重复载入全部已采用源键。签名校验并行，保持逐文件 SHA。定向测试覆盖同源竞争、密集竞争和同一主张内重复。

- 62964401 在 27 分 13 秒上限结束，所有计费父分配均已结算。17,639 个来源有有效回执，尚待 471 个。签名终态清单及公开聚合写出；实际累计 37.9819075521／40，留存终验 2.0 小时。全域发布指针尚未签发。归属链的分阶段断点和有界检测唯一性校验已完成，36 项定向测试通过。
- 北京时间 01:06 通过校验的来源为 16,510 个。62962512 在 52 分 56 秒内完成原先超时的 14.31 GiB 来源，含 64,736,855 条原生规范检测和 1,710,831 条未闭合来源行。同时完成及恢复另一端的全部稀疏来源。父分配保留两份仅表头 CSV 的初始类型错误；使用同一表结构签发零行回执，两个实际来源均已核验。两段重叠计费节点内的追加工作落盘后可续。最后一个普通预算回收波次为 62964401，最多 27 分钟，优先从缺失的轻量输入恢复。
- 北京时间约 00:11 用六个已结算生产分配和四类真实输入重新核价。已有 9,333 个可复用来源，待处理 8,777 个。当时实计 34.884685/40；拟合约需 3.404 节点小时，按 439 来源的真实闭合与读回、约 9.13 亿来源候选的体量估算，终验约需 2.101 小时。中心预测超过余额约 0.39 小时。已提出一次最多追加 2.0 小时的明确请求，现有预算仍按 40 执行。密集补跑与另一范围共用资源，70 分钟配对作业 62962512 已登记；62962881 负责下一批互斥范围。
- 北京时间 00:00 保留 8,251/18,110 个来源回执。新参考与 439 来源的正式读回一致，六个不重叠的范围已有完成或在途回执。东段短曝光和 S82 高重复范围按实际输入分别排程。
- 62960793 的 14.31 GiB 输入进入源拟合后在 55 分钟到期，未生成唯一来源回执；Slurm 不允许延长正在运行的该分配。同一节点补齐五个已恢复旧成员的正式来源。极密来源增加有界独立拟合块，按原顺序合并；串行和并行的源与成员账本 Parquet 逐字节一致。后续与互斥普通来源打包共用主分配。
- 四个 7b91de7 旧候选分片按各自原始票据恢复，重新完成正式来源。同类其余范围由同一核查逻辑处理。
- 三个已结束生产父分配的实际新工作核价更新于公开容量统计。约 7,356 个实际保留来源时，余下普通及密集源拟合的折算为 4.427 节点小时。极端密集输入的排程和读回需同时考虑，持续执行已授权生产。

## 2026-12-10 · v2.7 接续统一生产

- 62961163、62961167 实计 0.392500、0.373056 节点小时，分别新增 960、959 个来源。按真实计费的有效 CPU 速率和四类签名输入的 CPU/字节估算，3,996 个回执时还需约 5.506 节点小时完成源拟合，预计新增分片约 241 GB。S82 当时仅四个保留块，估计需随生产更新。实计 32.101908/40，终验保留至少 2 小时。两个跟进范围 62961916／62961921 已注册。大范围内遇到另一候选源码票据，按冻结 7b91de7 补齐精确恢复入口。
- 62961269 闭合并科学读回 439 个保留来源，23,289,814 个唯一源，12,991,094 个有限解，355.03 deg² 联合几何机会。归属 141.2 秒、科学读出 51.8 秒。已同步三个公开统计。暗档 23–23.5 等共 2,336 个严格共同 QSO，P68=25.03/17.28/92.83 mas/yr（本表／Xiao／NSC）；现有 HLC/GPS1+ 对这一保留范围的该档没有恒星机会。下一两个 60 进程生产范围 62961366／62961368 已登记。
- 九个旧增量分片均按原程序复现并达到原记录 SHA；保留受影响旧文件供追溯。62961163／62961167 在两组互斥的 1,152 来源范围以 56 个工作进程继承已存回执。62961214 在归属回执路径变量被覆盖处退出，修复后 62961269 已进入实际闭合。23:13 核对累计已计费 30.247185，含活动预约 33.234685，另预留终验 2.0。容量读回仅以新工作和真实已结算父分配估算持续速度。
- 首批真实扩展累计 439 块留存。来源进程日志定位到两种情况：九个旧增量文件与各自原回执不符；最重的留存核心长时间停在原生 CSV 的误差恢复。使用 02fd971 的冻结程序在 PScratch 独立目录恢复，已返回的副本均与旧 SHA、完整计数及输入票据一致。大文件误差恢复改用带原 SHA 校验的单次分块扫描；跨三块、缺测和篡改回归通过，测量与误差输出逐值相同。
- 恢复登记首批及两个并行互斥生产范围，作业 62960793／62960798／62960802。来源统计单列新工作；总时长核价区分重用与完成父分配的实际计费。留存读回以初次归属阶段的实际来源清单为准。用保留小分量统计核对期刊图的星等密度、误差分量和输出格式；外部验证样本不足时图由证据表替代。
- 62960606／62960743／62960744 在加载阶段受现有 Python 3.8 的 `with` 语法限制退出，没有进入源计算。改用兼容语法，并按 Python 3.8 解析源文件。复用已存参考和 59 块。稳健拟合仅在权重逐位相同的固定点省略重复求解，3,000 个模拟数值例的状态、权重、影响矩阵和协方差逐位一致，本地内核耗时 0.511→0.412 秒。
- 62958963 完成唯一四分量参考组装。来源预登记批次在 30 分钟上限前保存 26 块，加上小分量共 59 块，参考与成功块均可复用。该节点峰值约 294 GiB，未完成的密集块仍在关联。将候选遍历和证据写入改成有界批次，失败日志随块记录。10 项生产测试通过，跨分批和 RA 接缝的对照逐项保留关联及证据顺序。
- 用 30,698 个登记天区中心、边界和随机坐标核对归属索引，结果全部相同，批量查询由 4.10 秒降至 0.29 秒，索引构建约 0.20 秒。保留依赖相同的既有回执。
- 62952692 完成实际主图修复及数值导出。主分量 166,106 个物理组仍相连，保留 31,646,415 个训练参考及 609,329,132 条测量。
- 最终 DCR 62952769 产出候选参考和首批记录，因空 Parquet 字段类型退出。修复并从相同冻结输入恢复，62955596 的关键 PM 终点缺完整暗档。累计实计 0.957222 节点小时，冻结原生坏测量修正后的基础模型。配对位置结果、图和适用限制记入 [本阶段报告](reports/experiment_A_v2.7_integrated_production.md)。
- 主点解 62952814 运行。安排六个互斥抽样范围 62955846／62955848／62955850／62955852／62955859／62955860，之后依次组装参考 62955861、正式保留分片与科学读回 62955862。正式阶段沿用已核实的运行范围和 40 节点小时总额。
- 同一主点解分配中执行三个小分量的正式分片。最初保留 29 块，极短基线的二维状态协方差外推在部分其他块累积舍入误差。替换失败路径为直接影响矩阵传播并按标准化状态核查正定，保留已成功且依赖相同的签名。主分量正式读回改用代码修复后的 62956250，初排 62955862 未计费取消。
- 旧高自行挑战的 SDSS 原生标签不同。三真实视场的检测按原生 run/camcol/field/row 完全吻合。两巡天均改走物理标识，全部 564 条归档候选恢复实际成员，覆盖 43 个归属块，与已有成功块无交集。两次核对在已分配节点内执行。
- 33 个小分量来源完成实际闭合和读回。1,710,303 个唯一物理源、1,092,866 个有限解、8.177 deg² 联合几何机会。保留 29,074 个形式位置超出登记足迹的已闭合源及其实际状态。DuckDB 1.1.3 的面积读回改走连接结果，原生几何分片按签名复用。更新后正式主分量保留首批为 62956880。
- 62952814 完成全部稳健点解、第一次同步抽样和并行留存任务。父分配计费 0.953056 节点小时，有序乘积逐位一致，最后一次正规方程相对残差为 9.58×10⁻¹¹。六个后续抽样范围进入实际调度。
- 在运行抽样的 62955846 节点内完成全登记几何机会。原生扫描和 CCD 的 0.05° 积分给出 12,821.13 deg² 联合时基机会。保存面积签名，完整参考组、足迹和源码一致时复用。原始生产支持面积与实际主表验证保持各自分母。
- 全部六个后续抽样范围已在独立节点执行，首个范围已完成。主参考组装仍为 62955861，正式保留首批和资源核价使用 62957699。更新采用 GPS1+ 固定普通区域母样本的版本保持相同主表目标策略。
- 48 份抽样全部完成。六台父分配计费 3.626944 节点小时。为减少排队和重复初始化，将尚未运行的参考组装与首批读回合并到短作业 62958963。Slurm 拒绝引用已从活动队列清出的旧父作业后，重新核对六个 `COMPLETED` 及全部技术回执再提交。
- 快进到 5637434，完整读取最新任务、参考选择和预登记。核对 113／28 个终态父分配及 PScratch 可用量，累计 23.318/40，保留最终读回两小时。
- 主分量原生坏位图/导出提交 62952692，候选 APO r+DECam g/r 的独立最终试验单列 62952769，计费上限 1 小时。主分量的可恢复有序点解 62952814 依赖数值导出。既有三个小分量保持同一成员版本复用。
- 接通生产策略签名、光度与天测的独立资格、实际原生成员和状态账本、参考模型、区域归属、协方差和原生足迹。测试两轮缓存的闭合子集、冲突 SQL、已签名 QA 输入、实际孔径位置与历元。完整数据验收仍随 NERSC 生产推进。
- 后续按相同正式流程保留稀疏、普通、密集、S82 的首批成果，测归属和科学读回成本。方法和命令见 [运行说明](docs/running_production_v27.md)。

## 2026-12-10 · v2.7 scientific review and integrated production handoff

- Audited head a2d030b4c6643c80c374a5aa879752f934f4db20 across code, summaries, report and actual DCR figure. Adopted global statistics remain v2.6; new-stage charge is 4.010, cumulative 23.318/40.
- Recorded the user's acceptance of the existing reference-galaxy selection. Confirmed 724/1816 spectroscopic galaxies would be lost to the transferred colour cut; closed further threshold exploration. Kept native bad-measurement repair distinct.
- Identified actual candidate scope DECam g/r/VR, with SDSS/APO r present only in the separate position test. Preserved favourable independent DECam increment evidence and explained rare-tail sampling precision in the former adoption gate.
- Identified production integration tasks: source r drawn only from adopted astrometric members, status/boundary/member ledgers, actual role/signature wiring and final global identity closure. Exact-member parity is useful; altered members still require fits.
- Added reports/review_v27_20261210.md, docs/next_stage_20261210_production.md and docs/current_task.md. Updated AGENTS/PROJECT_CONTEXT/PLAN and paper-figure guidance. The next task makes one bounded prospective SDSS-inclusive DCR decision and proceeds to one full catalogue/science delivery; uncertainty closes with base rather than another trial-only stage.
- Preserved the existing 40-node-hour authorization and >=2 delivery reserve. Proposed +7 stays subject to a concrete full-run forecast. No science jobs, catalogue products or aggregate data were changed by this documentation commit.

## 2026-12-10 · v2.7 预算内验证与计费读回

- 完成 DESI DR1 Iron 原生列分块读回。2,728 个高质量唯一光谱对应中有 2,706 个星系、19 个 QSO 和 3 个恒星；颜色纯化会排除 724/1,816 个在可检验色域内的确证星系。无采用依据。
- 五个已登记 QA 输出经 SHA 读回。同一父分配内纠正成员 SQL 的 step 成功；父作业的初次退出仍保留，其余四项均正常完成。
- 从两个阶段账本查询 141 个终态父分配。v2.7 计费 4.010 节点小时，累计 23.318/40，余额 16.682。核对主分量及三小分量全域影响。没有启动未经核价的全域参考与源重放。
- 汇总既有目录科学数、本轮独立采用判断和下一次可批准的单项资源。更新 PLAN 与 PROJECT_CONTEXT，保留冻结 C0/M0 及全部私有产物。

## 2026-12-10 · v2.7 原生归属和三个完整小分量

- 打包分配 62950466 完成独立组置信区间，三种 DECam 参考选择的方向性绝对斜率变化区间均含零。
- 真实重建三个较小完整参考分量，352 组、69,467 位置、8,147 训练参考，全部 48 抽样读回，24 次观测因参考失去第二组支持另外退出。
- 修复成员追溯 SQL 的 DuckDB 1.1.3 保留字及列引用。在已获分配的同一 CPU 节点追加独立 step，核对到 59,939 个一对一但成员变化、24 个可能拆分、174 个跨先前多个源。同一父分配内 step 不重复计费。
- 6,448 个冻结的形态中性增量光谱源按 mode 回放。联合多历元两档的北向点估计改善但配对区间含零，NSC-only 的原生精度较低。旧 C0 无用过的光谱身份不混入训练。

## 2026-12-10 · v2.7 紧凑 QA 作业恢复

- 62949563 启动时模块名前缀重复，7 秒后失败，未进入科学计算。按工作器的短模块名重新提交；引用原参考试验、完整坏位审计和 62946282 稳健拟合结果，复用全部科学分片。失败分配纳入实际计费。
- 本地验证 DESI FITS 原生布尔位解码、配对验收边界和 10 项坐标/颜色/主样本测试。

## 2026-12-10 · v2.7 独立稳健自行试验完成

- 62946282 以 945 个来源分片完成 186,345 条已登记比较记录的稳健拟合及配对汇总，父作业 21 分 25 秒。两档 DECam 独立样本分别为 2,991/558 个 QSO；北向零点 −0.755→−0.318、+0.293→+0.566 mas/yr。
- 亮档有方向性改善且 P68 降低，尾部非退化区间不达预设容限；最暗档北向恶化。纯化方案损失约 41.7% 条件训练身份，两档北向变化均无确定收益。保留基础项，省去额外 DCR/颜色纯化的全域重算。
- 查看 HLC/GPS1+ 的独立分母、外部误差与条件覆盖；确认小样本和共享 SDSS 的解释范围。等待已提交的紧凑 QA 作业读回剩余原生质检、真实成员及参考重放。

## 2026-12-10 · v2.7 自行重拟合与图

- 62946282 已在真实 Slurm 节点执行冻结成员稳健拟合。将四个未获分配的共享核验证作业与配对终点打包进一台节点，62949563 在前置成功后运行；旧待启作业零计费取消。
- 使用独立留出位置的真实二维计数，绘制 DECam g/r/VR 与 APO r 的残差和方向项。检查双栏尺寸 PDF/320 dpi PNG，色几何线段限制在真实支持域。发布配套输入和图件校验和。
- 检查历史计费，85.86 百万源阶段 14.866 节点小时、44 个分布式 draw 3.610 节点小时。此对照未含本次新目标范围的额外成本。准备三个完整小分量的重放读回，以免用任意裁切参考图替代实际闭合验证。

## 2026-12-10 · v2.7 全域坏位与真实拟合读回

- 恢复时已收齐 18,110 个原生参考坏位分片。全域去重后，主参考分量的训练集中有 376,251 条 SDSS 和 6 条 NSC 坏测量，涉及 4,349 个 SDSS 组和 4 个 NSC 组；三个小分量也各有坏位。光删坏位就会改变现有四个参考分量。
- 四个整核源试验共 209,076 行、104,050 有限解。相同物理成员的 36,021 个既有自行逐值复现，两轴最大差值为 6.39×10⁻¹⁴、2.84×10⁻¹⁴ mas/yr。该试验评估选择、可复现性及成本，跨核身份需单独闭合。
- 既有公共参考边界下，质量组 DECam g/r/VR 留出位置结果分别为 −20.63→+6.29、−6.17→−0.06、−34.42→−17.70 mas/mag。独立暗端四参数重拟合及配对区间仍在执行流程中。
- 光谱纯度首个父分配 62945750 超时。检查了逐步 I/O、CPU 和内存，分离 SDSS FITS 并行测光回接与 DESI 顺序列扫描，记录进度，复用冻结身份及参考试验。重试 62949139 经余额预检提交。
- 恢复检查时 v2.7 实计 3.485 节点小时，累计约 22.793/40；另为最终核验留 2。生产参考解和源目录保持归档版本。

## 2026-12-10 · v2.7 固定参考与独立验证身份

- Slurm 已校验 1,112 个输入分片，984 个原区域与 128 个额外来源共 960,964 次参考测量，28,826 个物理身份，14,063 个为留出身份。原生坏位标出 649 次 SDSS 测量。
- 19,582 个身份具备可检验的去消光颜色，11,889 个符合 SDSS 系统的轨迹相容规则。原 Gaia 排斥后的试验中，传播 DR3、互为最近邻并符合显著运动的对应数为零。独立光谱分类和完整曝光组对照仍用于检验纯化。
- 将论文机制图的输入绑定到覆盖 APO r 的全波段诊断回执；稳健 PM 采用评估仍按预登记 DECam g/r/VR 组合。

## 2026-12-10 · v2.7 真实入口与固定样本先导

- 从 7dc1ef1 建立工作分支，公开验证继续引用 7db7a8f。预登记主星等、SDSS 原生质量位、天文台当地夜、未用来源、两暗档主要终点和配对区间。见 [预登记](docs/protocol_v27.md)。
- Slurm 62945289 从冻结的 984 来源按哈希选取 16 个，读取实际归档 SDSS 整型质量位及 modelMag。在 21,478,702 条块内检测中放回 2,595,593 条，退出 16,176 条。4,426,943 条参考记录中 2,102 条未过入口。重复天空缓冲区仍在这些计数中。
- Slurm 62945523 在上述来源中心半径 0.065° 内保留 14,007 条试验记录。其中 7,848 条有有限自行，5,893 条缺 r 星等，184 条入选检测在图中缺支持，1 条位置误差从原生测量恢复。记录只用于试验时间、字段和测量支持。跨区归属、纯近邻身份与参考自身协方差需进一步闭合。
- 运行 py_compile 和六项历史颜色/自行测试。旧科学分片保持可复现。对完整参考成员重新核验原生 flag、按独立物理身份评价 DCR，并在充分成本证据下决定全域更新。

## 2026-12-10 · 科研审阅与下一阶段完整任务

- 按用户新要求审阅 v2.6 科学提交 7db7a8f216ec17397c4c6a791f8694bfd71ba4ba 的方法代码、聚合及实际P1/P2/P4b/P5/P6图；未运行真实科学数据。
- 确认全部18,110来源的492,746,434有限解、全域12,940,040留出星系和2,718,147直接成员独立光谱对应。现行精度比较使用long_joint条件；统一宽主样本的统计口径写入新任务。
- 用户明确只保留一套目标主样本和一张正式主表。记录目标200mas/SNR/参考12mas入口、0.7″纯近邻退出、旧M0 claims及选择依赖签名问题，要求以误差/状态和增量更新落实新政策。
- 核实参考链的实际形态/质量/隔离/外部veto与30%留出；添加Pal5颜色关系的适用系统、误差协方差及观测色/去消光色区别。参考污染需独立标签实测。
- 明确v2.6跨仪器残余DCR的正负证据、固定权重范围，以及参考角色回接、本地夜定义、draw中心化约定、自包含交叉协方差的合并核验。
- 新任务按一个科研阶段完成参考纯度×DCR配对、一个采用模型、最多一次必要全域更新与科学图；延续现有预算余量。保留原数据和历史结果，未更改科学代码或现有聚合。
- 文件：[审阅](reports/review_20261210.md)、[任务](docs/next_stage_20261210.md)。同步更新AGENTS、PROJECT_CONTEXT、PLAN和论文图规范。

## 2026-12-10 · v2.6 全源与科学验收完成

- 结束原生身份的分区核查。NSC 与 Xiao 的归档分母分别为 665,187,381 和 262,548,338 行，全部状态与独立逐分区读回一致。双向逐成员核验 15,120,827 条跨核心记录。全域有限地基解 492,746,434 个。
- 短分配并行计算互不重叠的 Xiao 输入、128 个双向身份分区及 NSC 读回；归档行、源成员与此前签名结果均保留。短分配的首次提交混淆空间余量与节点内存参数，调度器拒绝提交，修正后成功。终态读回作业用时 8 分 11 秒，原排队备用作业在取得成功回执后取消，耗时为零。
- 直接排除参考训练成员后，以相同谱源合并原 M0 与新增联合解。21–22、22–23 等对 Xiao 的 P68 改善为 9.4%／15.9%，两档共同 QSO 数 754,948／300,768。生成并检查图 2 的 PDF/300 dpi PNG，保留原 M0 图和未采纳的 DCR 结果。
- 最终执行 `scripts/check-v26-science.py results/summary`，核对全域面积、母表、模式、光谱、外部恒星和预算。113 个父分配中 84 个零计费取消；已完成、失败、超时各消耗 9.866、2.566、6.877 节点小时，合计 19.308。数据保留在个人 PScratch，公开仓库保存去标识汇总与论文图。

## v2.6 · 全域独立光谱与解的适用范围

全域 492,746,434 个地基源与实际 C0 训练成员完成回接。竞争后的光谱母样本排除 25,178 个训练或混合身份，保留 2,718,147 个直接成员独立对应。以同源三方 P68 分开评价原 M0、新增长时基与单巡天解。角色和光谱汇总均已 SHA 读回。 [科学报告](reports/experiment_A_v2.6_color_completeness.md)

## 2026-12-10 · 原生目录身份的分区归并

- 全部 17,767 个有新增成员的来源已保存 NSC/SDSS 实际检测与原生编号对应。全域单次 SQL 在同时计算两个对应方向时达到 14.9 GiB 内存上限，未完成原生归并。以观测编号、地基成员、原生编号三次确切键分区，分别核验双向多重度和原有竞争。
- NERSC 的 DuckDB 1.1.3 要求显式命名同一查询中两个 Parquet 扫描。NSC 四套输入分区均已签名，改正连接别名后可直接继续。按生产 DuckDB 版本运行身份、边界、归属、颜色及运动相关的 20 项定向测试，均通过。
- 终止作业独占的 DuckDB spill 有 500,971,077,632 字节，仅释放已确认结束且无恢复接口的临时页；源数据和签名中间产物均保留。单元验证覆盖重复原生行、竞争旧解、一对多、多对一及未获地基解的原生来源。

## 2026-12-10 · 同掩膜密度图的边界核查

- 492,746,434 个有限解中有 412,111,789 个位于固定的 0.025° 参考和时间掩膜内。初次制图核对发现八个源与其积分网格中心落入相邻 HEALPix，导致图上零面积格退出。源数密度的分子、面积改用同一积分网格中心分箱，源选择与 J2015.5 坐标仍用实际位置。
- 参考角色按真正读取的物理成员清单及其归属签名绑定，与对原生 NSC/Xiao 编号的对应可独立执行。同一私有数据的旧回执仍可读。
- 同一分配的富余核复算面积口径，全部 412,111,789 个源在图中计数守恒，联合样本为 170,227,048。S82 重测后最暗档为 8,031/8,204，新增 4,062 个长时基匹配，差值模 P68 为 21.47 mas/yr。已生成并检查图 4、4b 与 6 的 PDF/PNG。
- 在同一节点完成全部最终地基源与固定光谱位置的竞争配对：2,743,325 个唯一匹配，冻结 M0 分母 1,607,072 逐值重现。S82 的最终读回另区分原匹配、先前缺失和退出。

## 2026-12-10 · 全域物理源归属完成

- Slurm 62929761 复用 21 个已完成输入分区，核验全体 36 个输入分区、256 个成员前缀、256 个检测桶与 1,507 个非空天空格的球面邻源。最终 256 个分区均附校验和。
- 增量有 406,885,728 个无已知成员或位置竞争的有限解，90,498,404 个满足长基线条件。加上 85,860,706 个原 M0 解，共 492,746,434 个。下一步核对同掩膜面积与源数、外部源身份以及光谱/恒星最终分母。

## 2026-12-10 · 全域源归属的内存边界

- 18,110 个来源的 SHA 读回成功。全域原有 SQL 在第一步对 408,733,435 条有限候选排序时达到 DuckDB 的 111.7 GiB 内存上限，Slurm 记录失败运行 19 分 03 秒；依赖任务在分配前取消。原有六片、数值解和成员回执完整。
- 将同成员键分到同一前缀，按真实检测 ID 分区判重，按球面 NSIDE16 加完整相邻像素处理 0.7″ 竞争。每阶段写入有校验和的私有分区。代表区以原八核心的完整列双向核验，通过后继续同一科学口径的全域归属。
- 实际八来源的七个分区步骤已写完。双向验证发现 NERSC DuckDB 1.1.3 在跨库查询中无法解析嵌套视图；改用各自原生只读连接读取原始列，再逐值双向比对。
- 在同一已分配节点上完成八来源双向逐列比对，所有 127,866 个候选和 127,531 个唯一有限解相同。原成员、碰撞、自行、稳健权重和 4×4 协方差均进入比对。公开回执已与私有产物的 SHA 对应。
- 全域首次流式分区有 21/36 组闭合。一次宽成员列写出达到单个 DuckDB writer 7.4 GiB 上限；缩小 Parquet row group，改用单线程 writer 与有界并发。恢复时仍逐个验证原始输入和已完成分区，继续同一归并。
- 在模拟输入中验证重复成员、参与两个候选的检测、跨 RA 零点的邻源、与 M0 竞争及不同参考状态的隔离，并验证重试时复用同一签名结果。

## 2026-12-10 · 18,110 个来源完成

- 六个不重叠分片的来源注册 SHA 一致，全部候选及边界回执通过校验。核心内有 398,603,982 条有限候选，另有 10,129,453 条跨界记录得到足迹内候选归属。最终物理计数由全域成员和邻源竞争决定。
- 合并尾部节点运行 1:15:38 后正常退出，复用了其他所有签名分片；共同归属作业已解除依赖。六份去标识回执已逐份比对远端 SHA。
- 新增终验入口核对来源、角度掩膜、最终源角色、外部链接、固定机会及按父分配计费的总资源。完成所有下游读出后再发布最终母表与源数。

## 2026-12-10 · 源类转移的共同观测条件

- 实际 Slurm 读回完成，复用已计费的尾部节点。984 来源内匹配同仪器、滤光片、seeing 和实际近邻后，21–22 等的共同支持为 94 个 QSO 与 461 个星系，或 7,116 个 HLC 与 2,068 个星系。最暗档没有合格的共同条件格，限制已写入科学报告。
- 四个实际 C0 分量均可直接恢复训练身份。八个普通来源的 155,814 个地基解中，13,930 个有训练星系成员证据、5,769 个有留出星系成员证据；最先检查的单个来源 7,610 个解均无直接证据。对全域固定母表登记同口径的稀疏角色附表，复用地基成员归属分区。


- 已核回 0 至 4 号全域分片签名。最密集来源完成，5 号其余来源继续使用同一已分配节点。
- 在原色项足迹追加同仪器、滤光片、seeing 和 0.7″–5″ 实际近邻的源类对照，检验既有星系—QSO 条件差值是否由样本组成驱动。冻结样本数门槛以及近邻定义，保留无法共同支持的档位。
- 对照入口为 `class_conditions_v26`。已运行本地球面近邻与条件分箱用例，RA 跨界、中心对象剔除、两类样本门槛及加权有符号差均通过。用真实 Slurm 读出确定科学结果。

## 2026-12-10 · 完整归属后的恒星新增与改配

- 最大的 25.2 GiB 来源在 59 分 50 秒内完成，另一个 9.6 GiB 来源在同一计费节点取得完整回执。两个串行分片各因最后一个密集来源达到时限。全域已有 17,484/18,110 个边界回执，最后 626 个来源合并到一个节点，内存按真实峰值分配。全域归属以六份完整回执为前提。

- 在同一 HLC 机会分母上，分别计数旧匹配保留、新增解接替旧匹配、首次获得长时基解和退出；验收净增守恒。光谱母样本并列原 M0 与最终竞争后新增、失去的匹配数。运行针对这四种恒星转移的回归测试。14.3 GiB 的密集输入已在 33 分 28 秒内完成候选和边界回执；其他来源仅使用各自的已签名结果。

## 2026-12-09 · 识别密集视线的单核拟合耗时

- 一份 8.65 GiB 输入处理到分片只剩单个进程；待处理最大输入为 25.2 GiB。增加可选的轨迹内层并行：一次建立整场原有候选和竞争邻域，再按固定顺序分发相互独立的拟合，保留成员、参考系及原有回执。在已有的 0.6 GiB 真实普通核心使用 4 个进程复算，全部输出字节重现原 SHA `b753b749`。三个 9.6–25.2 GiB 未完成核心分别运行；其余未完成来源复用已计费节点，终验仅消耗流式读取回执的内存。

## 2026-12-09 · 全域归属后的 Stripe 82 竞争匹配与论文图分母

- 全域与原 M0 的候选按 HLC 赤纬范围各读一次，按整数赤经排序后逐段匹配，保留原双向竞争、平移对照和 0/360° 接缝。图 4 的二维密度、星等与恢复率从同一签名的终版恒星对导出。图 6 单独展示长时基质量选择。验证命令为 `pytest -q tests/test_increment_closure_v26.py`，3 项通过。下一步用全域回执核对比较分母和图内总数。

## 2026-12-09 · 在真实边界数据上验证全域归属实现

- 使用全域生产节点的空闲核，按最终 `--include-boundaries` 路线再读普通八核心。唯一有限解从 126,107 个变为 127,531 个，联合长时基质量解从 33,183 个变为 33,184 个。1,748 个延迟归属中有 324 个最终在登记足迹外。回执通过 SHA 核查。

## 2026-12-09 · 完成全部有界高自行挑战视场

- 复用已签名的 53 个小区，在全域生产节点的空闲核完成最后一区及合并。54 个视场齐全；预登记测试集 27 个目标，有地面双巡天机会的 19 个中，静态法恢复 1 个，运动法恢复 18 个。保留搜索超限和小样本约束，已注销独立补跑分配。

## 2026-12-09 · 高密度挑战视场的有界运动搜索

- 最后一个高密度视场仍在逐条验证运动假设。冻结规则在第 60,001 对合法种子出现时弃用整场运动候选，现先计数到同一边界，避免对最终必定弃用的视场先运行全部稳健拟合。保留原有成功回执。原版与新版在 16 组逐轨迹／超限比较完全相同，另有 6 项回归通过。

## 2026-12-09 · 恢复三类天体的同条件零点对照

- 已签名的 984 个最终 PM 分片全部保留。共支持分箱的星系东向列名 ge 与 pandas 比较方法同名，汇总阶段减法失败。改为显式列索引，验证两轴加权差值，再只重跑聚合。

## 2026-12-09 · 全域 M0 增量、归属与外部身份登记

- 六个独立节点分区共 18,110 来源块。首分区提前使用已有节点的空闲核；同一分区的后继作业在原分配结束后按 SHA 继续。全域的成员／J2015.5 归属、原生别名链接、固定掩膜源密度及 HLC 共同竞争比较已按依赖登记。原始及逐源数据留 PScratch。
- 最终逐目录核对 NSC、Xiao 的输入数和每个原生状态，另核对地面唯一数、形态中性质量数和未成解候选回执。未关联的外部行不能直接相加估算天体数。

## 2026-12-09 · 恢复全域增量提交

- 全域留出星系父作业已成功且有签名产物，Slurm 控制器已清除其依赖记录。首次提交未生成作业。批处理现在从本阶段账本和 sacct 检查已完成且退出码为零的父作业；其他前置任务仍使用原生依赖。

## 2026-12-09 · 暗 QSO 北向色残差与发布模型决策

- 984 个来源块的同源控制完成。两档 QSO 的北向中位由仅组平移的 −0.619、−0.309 改为 −0.172、+0.089 mas/yr，独立 run 敏感区间支持改善。90Prime/Mosaic3 的独立位置检验退化，HLC 最暗档北向仍为 +0.966。全域保留 M0，并保存 P68、误差覆盖和逐波段斜率贡献。

## 2026-12-09 · S82 固定 HLC 恒星机会与真实自行差值

- 全部 397 核心中，22.5–23 等由 3,969/8,204 升到 8,032/8,204；4,063 个新增长期解的差值 P68 为 21.48 mas/yr，1,470 个超过 20 mas/yr。二维图并列原有、恢复恒星与 GPS1+ 真实密度，保留两轴散布和尾部。已核验聚合 SHA 及 PDF/PNG。

## 2026-12-09 · 完成 Stripe 82 全部 397 个注册核心的形态中性增量和区内唯一性核查

- 区内 15,195,517 个唯一有限解，其中 4,687,478 个满足联合长基线条件。保存三份经 SHA 核查的计数，边界分开登记。脚本支持在全域归属完成后，以相同 HLC 分母再测一次。已通过完整地面成员／邻源闭合回归测试。

## 2026-12-09 · 将普通区观测机会落实到每颗恒星的位置

- 读取与冻结足迹一致的 SDSS 原生窗口。302 个物理 run 覆盖 GPS1+ 验证位置，同 run 的相邻 field 计一次。21–22、22–22.5 等单 run 的固定机会分母分别为 83,907、8,845，扩展后分别保留 66.20%、33.22%。按位置、原生档案标志和外部测量误差的限定见中文报告。

## 2026-12-09 · 确认普通区固定外部暗星分母的增量

- 120 个非 S82 可读 GPS1+ 视场共 272,127 个机会。21–22 等的 M0 或长基线唯一匹配从 42.61% 提至 75.12%，22–22.5 等从 21.99% 提至 45.85%。已按同一视场、星等、GPS1+ 输入和误差档重权，原／新差值 P68 分别为 28.28／30.19、31.73／33.63 mas/yr。此结果约束外部一致性和身份可用率。

## 2026-12-09 · 完成全域留出星系科学图

- 全部 512 个桶经 SHA 和行数核对后得到 12,940,040 个独立星系。1,264 格通过显示门槛，覆盖 12,401.19 deg²。已核验图 1 的两轴中位、NMAD、与图 2 的统一色限和向量版。370 格的两轴主导 run 重采样 95% 区间均在 ±0.5 mas/yr 内。
- 同一整节点的空闲资源同时推进配对色项与普通区增量。节点结束后，其已签名来源块转到 S82 分配继续。

## 2026-12-09 · 实测独立位置预测覆盖

- 在已计费全域星系节点的空闲 CPU 完成 4,000 颗留出星系的整 run/UTC 夜预测。21–22 等仅有一个早期 run 时，其留出位置的径向 P68 为 415.3 mas，多 run 为 183.2 mas；晚端留出为 94.7 / 92.3 mas。仅同步聚合，SHA 已核实；撤销尚在排队的重复分配。

## 2026-12-09 · 完成光谱空间散布图并登记整组位置预测

- 图 2 从更新后的实际光谱样本逐格绘制两轴 NMAD 及中位，统一零点 ±4 与散布 0–12 mas/yr 的显示范围。已检查矢量、位图和两档显示分母。
- group_prediction_v26 在冻结成员上预测整次早期扫描或整晚晚期位置，保留训练时基不足的分母。已验证两轴线性轨迹和完全共享参考偏移在差值协方差中抵消。科学分布使用 NERSC 真实留出成员。
- 截至北京时间 17:51，累计父作业实际计费 1.3552 个 CPU 节点小时，含失败分配。全域增量的六个分区已核对取数范围，尚待代表区验证。

## 2026-12-09 · 恢复高密度 S82 分片

- Slurm 确认并行验证节点发生内存耗尽。保留已签名的增量、光谱及误差结果；S82 从 44 减为 22 个进程，补算未完成核心与运动挑战区。全域星系另用已登记作业，避免双写。

## 2026-12-09 · 在净新增 DESI 身份上完成三目录独立比较

- 339,707 个新增光谱身份在三目录严格共有。21–22、22–23 等分别有 222,511、43,354 个共同 QSO，M0 的二维 P68 为 7.208、8.924 mas/yr。各自与同源 Xiao 地基解及官方 NSC 比较，保留零点和长尾。
- 普通区运动验证 48/48 核心完成，低速样本从 199/205 提至 201/205，50–100 mas/yr 两个机会均未恢复，其他高速档没有机会。位置扰动仍有 957 条轨迹，单目标身份需要独立证据。
- S82 高密度核心的真实 RSS 上升，另行复用节点的星系计算已将 203/512 个完整桶存盘，释放内存供 S82。已登记的后续星系作业按相同签名读取这些桶。

## 2026-12-09 · 发布全足迹分层误差预算

- 426 个预登记空间分层，356 个核心共 28,118 颗合格暗源。按真实 run 与星等，SDSS 占条件 PM 方差的加权中位为 70.85%–76.03%。半 NSC 误差情景的典型收益 9.42%–11.59%。图 5 与公开密度逐箱核对了计数。
- 普通八核心 1,748 个跨边界候选中有 1,424 个取得登记范围内的新归属，仍须排除成员竞争。普通区高自行验证发现静态轨迹是 tuple，旧读出把它当作多轴 NumPy 索引；已修复并补充针对性测试，9 项定向测试通过。已在正在运行的分配内续算，成功分片复用。

## 2026-12-09 · 完成整观测组留出的颜色方向检验

- 984 个预登记核心，主分量 14,732 个训练星系、13,394 个实测颜色误差。全部训练身份回接 48 次同步扰动。独立组 DECam g、r 与 VR 残余明显减弱，90Prime g 和 Mosaic3 z 加大；SDSS r 越过零点。已发布十一种仪器/波段的分母、斜率及图 3。
- 目标自行与覆盖的同源判据仍独立执行。六项验证使用同一整节点的独立并行进程，全域星系在已计费的空余 CPU 上复用成功桶。

## 2026-12-09 · 核验全域首个物理星系分片的实际成本

- 在已有计算节点按全域相同源码、原始分量及实际历元完成第 0/511 号物理身份桶，取得 25,977 条原生分量级有限拟合。单核 36.6 秒，峰值 849,988 KiB。该分片同时包含留出与训练控制行；最终地图只计去重留出身份。
- 按签名与 SHA 核对后将产物链接到正式断点目录。全域作业的最大壁钟从 150 调为 90 分钟，其他成功断点继续复用。
- 已登记普通区 GPS1+ 的独立验证，沿用原 128 视线、剔除 S82 归档来源块。闭合后再同时传播原有与增量轨迹到 J2010，通过互为唯一、位移和实际机会掩膜衡量新增暗星。定向闭合测试通过。

## 2026-12-09 · 核验母表别名并冻结不同源类的零点对照

- 在已分配节点中通过真实逐成员别名读回同一地基对象的 NSC 与 Xiao 原生身份，同时核对未解候选表的八个字段。
- 配对目标复用已读取检测的 SDSS r、g−i、实际时基、主导早期 run 与星空位置。按相同条件将星系与 QSO、亮恒星或 S82 源比较，保留分母与缺少支持的格点。星系和 QSO 两轴零点图统一采用 ±4 mas/yr 色标。三组定向测试共 8 项通过，跨源类科学读出待全域星系及配对 PM 完成。

## 2026-12-09 · 验证实际目标的色项及误差传播

- 从已登记的 240 个来源块中取首个有暗端 QSO 的场。34 个 QSO 与 1,193 个 DR3 亮星均取得配对误差，其中 34 / 1,181 个有测量颜色与仪器支持。初次元数据读出把后加入的亮星计入光谱分母，已从固定输入重读为 34，并复用相同逐源结果。
- 候选模型和 M0 的独立广域科学比较继续执行。此有界数值检查不作系数采用依据。

## 2026-12-09 · 完成普通区增量与两套原生身份的直接比较

- 八核心新解从物理成员回接 114,731 个互为唯一的 NSC 身份、56,459 个互为唯一的 Xiao 行；多重关系和旧源占用另记，跨目录数不能相加。实际运行确认旧版 DuckDB 的嵌套视图由所属主库解析。全域外推须等待全部分片闭合。
- 使用同一已计费的共享分配，同时检查全域物理身份重新分片；不因别名读出而重新拟合源。

## 2026-12-09 · 完成全域真实历元回接

- 18,110/18,110 个来源块，214,407,093 + 51,523,797 = 265,930,890 条物理测量；两段使用同一入口 SHA，最终合计与去重参考入口逐值相同。西段失败留下的成功分片经签名复用，复查续算用时 5 分 41 秒。
- 共享区旧 DuckDB 在跨库使用持久视图时要求在原库解析其依赖；归属表改为其所属只读库，重新验证真实普通区别名。天空图需完成 512 个物理身份桶的自由 PM 拟合；时间回接数量不能作为可拟合星系数。

## 2026-12-09 · 修复历史核心可选测光输入

- 全域东段 9,040 个来源块已闭合，共 51,523,797 条真实观测。西段实际诊断发现三个早期核心的签名清单未登记 sdss.csv。它们具有已核验的检测及真实历元，原读取器错误地要求每个核心都有后期布局的测光文件。
- 回接程序核验必须的检测；对已登记测光仍严格验 SHA，早期布局按真实物理 ID 回查公开 rerun 301 的 photoObj。无可信颜色的行保留 M0。通过可选输入与已登记文件篡改的回归测试，原成功分片哈希继续核验和复用。两个早期核心已用原始发布测光回接 63,491 和 36,592 条真实观测，其中 6,703 和 5,141 条有可信 r−i。余下核心随续算处理。
- 闭合的增量成员可用签名测量别名回接两套外部的原生身份，保留一对多和已由 M0 占用的证据。两分片模拟实测读回和断点复用通过。
- 增加可重复的暗端两端条件方差对实际时基的二维密度读出，按真实单／多 run 和星等分层。

## 2026-12-09 · 验收同步参考误差并合并独立计算

- 真实 240 个来源块通过 48 次同步 C0/色项抽样。4,734 个训练身份全部回接原始抽样索引，其中 3,771 个取得可传播的实测颜色协方差。条件 PM 误差的覆盖将单独给出可计分母。
- 将互不写同一私有输出的 S82、三目录、误差和运动验证程序组织为单节点独立进程，各自保留回执、实际线程上限和日志。已有有效分片按原验证逻辑复用。

## 2026-12-09 · 完成普通区物理身份闭合和 GPS1+ 恒星对照

- 122/128 个实际 GPS1+ 视场取得有效逐星数据，159,949 个唯一匹配，位移对照 302 个；六个只有字段描述的响应分别记为未验证。早期接口返回的空统计作废。
- 普通八核心 126,442 个有限候选闭合为 126,107 个，包含 8,128 个 SDSS-only 解及 33,183 个长基线联合解。公开汇总经远端 SHA 校验。原始数据保存在 PScratch。
- 一次共享验证分配因诊断命令检查尚未生成的目录提前退出。重试将监控与计算脚本分开，各步骤独立等待及保存回执。
- 色项诊断增加固定估计器下各仪器波段对两轴 PM 的贡献，并区分足够支持的来源核心的零点 P90。通过语法检查及四个定向测试；物理系数采用与否仍待独立 PM 读出。

## 2026-12-09 · 验证真实色项求解及跨界状态恢复

- 已回接前 240 个来源块。真实检查得到 234 个有限留出星系 PM，同一程序对 SDSS r、90Prime g/r、DECam g/r/i/z、Mosaic3 z 取得可解的几何色项。校正是否进入生产需读出固定样本的 PM。
- SDSS 单扫描颜色误差从发布 photoObj 读取；目标 r−i 与 g−i 的共同 i 测量在两色间传播，同一颜色扰动跨曝光共用。外部观测下载使用传输队列，科学解析与匹配仍在计算节点。
- 已加入交界成员重拟合、只读全协方差联合查询及源级颜色相关回归。六个定向测试通过。运行与回执口径见 docs/running_v26.md。

## 2026-12-09 · 核验增量归属与作业依赖

- 对照有限解生产器与归属读取器，修复回执字段 input 的读取。在模拟成员、共享检测及相邻旧源上重开持久 DuckDB，5 个定向测试全部通过。
- 依赖已更新到修复版本。将两批尚未启动的参考读取合并至单个整节点分配，逐块复用已签名输出。其它来源范围独立，40 个增量计费节点小时及 2 小时认证预留沿用。
- 阶段报告新增十二问对照，并标注历史样本与本轮实测范围。全域新物理源数量、星系图和颜色模型仍以独立回执为准。

## 2026-12-09 · 完成冻结参考图拆分和十六个核心的形态复核

- NERSC 逐组计数并核对 17,706 个 Parquet 文件，留出组共 261,217,795 次测量。前 40 个来源块完成检测 ID 和实际 TT 历元回接。图中输入数和最终有 PM 的物理星系数分别记账。
- 普通区八核心扩大到 126,442 个有限候选。S82 和普通区的旧 PM 均按签名复用，两个巡天的形态独立解释。四个合成测试通过，其中含固定组偏移的色项恢复和四历元运动轨迹。
- GPS1+ 的逐列 HTTP 请求虽返回合法表头，却全部缺少数据段。用实际远端小锥测试识别出服务差异，改用有 TABLEDATA 的全列返回；旧零行缓存保留作失败记录并排除于科学结果。
- 成功回执、继续条件及尚未闭合的科学问题分别见 v2.6 报告和计划。

## 2026-12-09 · Matterhorn 光谱读出和 M0 暗端空间零点

- 在 Slurm 核对正式 FITS 的 6,185,983 行。实际 SPECTYPE 是变长堆字段，旧 Astropy 对行切片失去堆解码上下文。使用正式 QSO 产品、定长识别列和可回溯的原始行索引，保留原 FITS。两次失败读取计入账本。
- 全部 1,129,077 个旧地基匹配通过扩大后的唯一性检验，新增 477,995 个。按 SHA256 取回去标识汇总，以 `deep_pm.paper_qso_v26` 渲染并检查两档空间零点的论文图。
- 全域星系、独立星表三方对照、颜色机制与全源身份闭合继续分别核验。各源和光谱行留在 PScratch。

# 工作记录

## 2026-12-09 · 启动 v2.6 全域留出星系读出

- 核对 GPT Pro 审阅、交接提交 591887d、科学快照 1171b96 及冻结目录归属。采用独立 40 个计费 CPU 节点小时账本，保留 2 小时供最终认证。
- 从原图全域去重后的 clean 表选取全部留出身份，以固定身份哈希保留 1/128 训练样本。按来源块保存成员，供实际历元和颜色回接。已核验 Python 语法、提交入口和 worker shell。

## 2026-12-09 · 核对v2.5科学结果并整理下一阶段

- 科学审阅绑定1171b9666b015b872d4e74bff92db23211e040fe，核对报告、汇总JSON、实现与实际科学图，并回查v2.3/v2.4和早期高自行实验。
- 确认生产85,860,706源沿M0；新增证据为八核心S82恢复、DECam g方向性色项及条件误差预算。全域星系图需要扩展当前40核心读出。
- 核实增量形态字段混用及time_rank政策状态，记录可复用已有PM的修正方法。当前QSO已含DESI，1,129,077本目录匹配与631,765严格共同分母分别使用。
- 核实NSC Gaia DR2 WCS标定、SDSS DR9+既有DCR、GPS1+/deepPM公开成品、HSC–S82/COSMOS测量成果及DESI Matterhorn正式QSO路径候选。
- 保存docs/next_stage_20261209.md，更新长期用户范围、科学上下文与全域绘图要求。任务书建议独立新阶段资源方案，实际执行沿用户确认预算；科学计算结果仍引用上述科学快照。

## 2026-12-08 · 完成地基发布输入账本与阶段科学交付

- 62879916 写全 135 个已签名 Xiao FITS 缓存分片。首版直接比较十进制长编号与 SAS 物理四元组，得到的零对应只反映编号命名空间不一致。核对官方位定义和 DR17 读取器 rerun 301。
- 分配 62880784 复用全部前序成员与 FITS 缓存。3 分 04 秒完成确切成员重读，随后闭合两个私有输入账本。Xiao 共 70,040,337 个互惠唯一对应、73,610 个竞争对应。NSC 对应 84,590,046 个及竞争 1,220,875 个。
- 66 个分配终态实际计费 0.191 节点小时。发布去标识统计与完整中文报告。M0 原推荐源 85,860,706；全域身份未决记录保留，交付的是可溯源输入状态，普通区的全源版本进入下一步独立验证。

## 2026-12-08 · 核实跨全域 NSC 的互惠成员

- 62879799 在 3 分 52 秒内由 86,479,459 条 NSC 对应证据确定 84,590,046 个双向唯一的已验收源链接。全部 18,110 份回执已纳入，NSC 支持母样本仍为 665,187,381 个发布别名。
- 在交互 shell 串联作业时，第一步 Slurm 从标准输入转发了余下命令，故该分配仅完成 NSC。worker 改为关闭输入，62879916 复用 NSC 结果执行 Xiao 与状态账本。

## 2026-12-08 · 全部冻结检测完成身份回接

- NERSC 共享交互分配 62879035 逐字节恢复同一 OST 上不可读的三份标签。恢复复现 NSC 跨曝光重用的编号，并通过每个原始 SHA256。串行重试密集核心通过，交互分配退出为 0。
- 合并 18,110 核心回执，1,661,268,943 条冻结已用测量均有发布身份，归并前有 273,868,506 条源与别名连接。目前 62879056 / 58 执行 NSC、Xiao 的最终一对一统计，62879059 对两个发布输入视图闭合。

## 2026-12-08 · 恢复卡在同一存储目标的成员输入

- 62875051、62875054、62875060 三个范围完成。62876051 保留至总计 18,106 个签名核心，最后三份小标签在同一个 OST 333 阻塞。已在分配节点核对进程为 Lustre 同步 I/O 等待，并停止旧分配，保留所有成功分片。
- 62876984 在下一次分配用不同 OST 的原始观测和标准化检测重建这三份标签，只接受 SHA256 与原登记完全相同的文件。无数据覆盖。触及内存上限的另一个密集核心走串行 8 GiB DuckDB 界限。
- 62876985、62876986 核对全域最终 NSC、Xiao 成员链接；62876987 校验两个母表输入账本的主状态并持久化数据库视图。全部按成功回执依次调度。

## 2026-12-08 · Stripe 82 恢复来源和长期联合质量

- 62875290 用 1 分 10 秒从原八核心缓存复现全部配对数。最暗档 174 个增量有 80 个形态退出、89 个已有两巡天合格观测但未定盲退出。168 个满足记录的长期联合与形式质量条件，扩展后恢复 276/285。
- 最暗新增质量子群对 HLC 的二维差值 P68 21.68 mas/yr，较原目录该区域同档 19.25 mas/yr 群体略宽。保留独立分母和源级质量。

## 2026-12-08 · S82 完成真实盲增量配对

- 62874518 在 1 分 23 秒内复用 8 份拟合回执，最暗档 HLC 固定分母 285，原已有 108，新增 174，位移负对照 1。169 个增量是联合多历元。最暗档新增的差值 P68 为 21.73 mas/yr；超过 20 mas/yr 的有 61 个。
- 发布同一分母和完整状态统计。恢复率表示八核心扩展候选与 HLC 的真实位置配对，误差尾和多历元共用 SDSS 观测保留为使用条件。

## 2026-12-08 · 按实际作业边界接续身份与外部比较

- 密集输入 62874360 在限制内存的全原始标签分组处仍耗尽进程预算。改为先与冻结物理测量内连接，再验证已用标签唯一性。4,000,000 条合成标签流式回接 2,000 条已用测量并拒绝重复测试，生产范围 62875051 / 53 / 54 / 60 沿用旧分片。对应两条闭合作业已登记。
- Stripe 82 拟合的 8 份回执齐全；62871374 在验证端将数值自行与字符串模式联列导致类型不适配。数值和字符串分别存入，实际缓存由 62874518 只进行配对和统计。

## 2026-12-08 · 发布留出星系零点及色差分布图

- 62873766 用 12 秒从既有留出拟合读取精度加权色差，逐组复现源数、曝光数、回归分数和信息量。补充 50 个有效 HEALPix 的星系零点图、两组实际 DECam g 位置残差密度。
- PDF/300 dpi PNG、字号、投影方向、标注和分母已核验。Gaia 图归入历史图件。

## 2026-12-08 · 隔离全域精确链接的并行 spill

- 全量范围 62871314 发现并发 DuckDB 连接共享 checkout 的 .tmp，一连接关闭时清理了另一个连接的临时文件。各核心现在分别使用独立 spill 目录并设定每进程内存。已签名且内容校验通过的分片直接复用。
- 四个受限内存连接的合成并行 spill 和逐条求和实际通过。基线、精确匹配字段、支持域及已签名分片判据不变。

## 2026-12-08 · 核验缺失解八核心和精确成员先导

- 62871371 完成 8 核心，形态中性新增 118,280 个可拟合候选，主状态闭合。数值协方差不稳定的 10 条保留为有记录无解。新候选尚无全域身份认证。
- 62871311 采用兼容签名的旧回执继续，96 核心全部通过，7,539,287 条冻结测量均有原发布别名，恢复四个全域范围的依赖。

## 2026-12-08 · 受限 DCR 对照保留 M0

- 62870672 在 4 分 57 秒内完成 16 核心的固定候选对照，11 核心具有拟合支持。11 个候选系数同为负值。22–23 等 138 个同源 QSO 的东、北中位由 −0.91/+0.62 变为 −0.96/+0.74 mas/yr，两轴均未通过零点接纳目标。
- 21–22 等的北向空间 P90 改善，东向变差。M1 不采用；现有源与参考图保持 v2.4 M0。旧固定星系位置、不同样本的验证结果与局部同期重抽样均保持各自口径。

## 2026-12-08 · 闭合 Stripe 82 暗端候选证据

- 62870371 在复用 249 个旧分片后完成全部 397 个实际核心。22–22.5、22.5–23 等分母 42,441、8,204，逐项加总闭合且恢复数与冻结 S82 回执一致。
- 最暗档 4,235 个未恢复源中，1,370 个近邻检测组触发形态门槛，2,799 个保有实际合格检测和共同参考及时基。后者的盲目录退出原因待成员核查，候选状态不计入新增源。

## 2026-12-08 · 闭合原生足迹中的 NSC 发布身份

- 62869347 在 7 分 46 秒内查验所有分块签名。参考支持内 687,031,488 个，上述区域进一步要求原生时间支持后为 665,187,381 个唯一 NSC 发布身份，官方有限自行 417,311,859 个，重复发布身份为 0。
- 核对 62869403 的 2,379 个固定暗源的条件协方差。SDSS 方差贡献的分层中位为 69.1%–75.8%，假设 NSC 独立位置标准误差减半，对本目录自行条件误差的中位影响约为 9.5%–12.3%。

## 2026-12-08 · 完成全域形态中性输入清点

- 62869184、62869188、62869192、62869194 完成四个独立范围。18,110 块签名汇总以相同注册 SHA256 闭合，按发布位置在归属矩形内有 909,344,314 条 NSC 别名，官方有限自行有 579,119,129 条。等待真实支持掩膜、去重与跨目录物理成员的结果。
- 62869116 的空源索引具有 DuckDB INTEGER 空列，导致字符串操作绑定失败。为物理键显式指定字符串类型，复用已签名可用分片，重建失败作业的依赖链。
- 八核心增量试跑 62869024 遇到接近同历元时的非正定 J2015.5 状态协方差。保留对象记录与数值原因，重新试跑时不输出该解，复用此前成功核心。S82 恢复式试验同步采用这一处理。

## 2026-12-08 · Xiao 与 v2.4 同足迹口径

- 62868935 用时 15 分 32 秒，对真实支持网格内 Xiao FITS 与冻结 v2.4 分别计数。Xiao 地基 219,050,757 行，Gaia 43,497,581 行。地基样本的 DESI PSF 为 62,397,770 行，其他形态占 71.5%。同掩膜内 v2.4 推荐源 85,209,477。
- 汇总按发布 PM 来源、原 DESI 形态和观测 r 分档，未把不同光度、不同形态物理含义及不同身份的边际差归因于某一门槛。等待全量确切成员链接、NSC 别名及暗端退出完成。

## 2026-12-08 · 留出星系零点进入受限色项检验

- 62868852 完成 40 核心的 29,821 个留出星系自由拟合。北向中位 +0.12 mas/yr。两组不共用 DECam g 曝光的冻结残差能检出同方向投影色项，系数约 −22、−24 mas 每单位颜色乘 tan(z)。
- 增加 M0、同边界无色项控制和 M1 的全二维配对解。模拟相关协方差用例复现输入组偏移、色系数和 48 次同步扰动。实际验证仍需通过固定 QSO/HLC 分母和零点门槛后才可考虑采用。
- 用户要求暂缓 Gaia DR4。在 v2.5 活动范围移出，已出版的小区统计留历史记录。

## 2026-12-08 · Gaia DR4 实测与 Stripe 82 内存重试

- Gaia 作业 62868777 在八个预选圆区成功核对实际 TAP 返回与 COUNT，运行 1 分 22 秒。21–22 等 975 个推荐源中 83 个有符合定义的可靠 DR4 PM，22–23 等 266 个中为 0。0.7″ 和 1″ 门槛在两档计数一致。新增 Fig. 5 PDF/PNG 和图注。
- HLC 作业 62868695 写入 249 份已签名分片后发生 44 GiB OOM。保留已完成分片，62870371 沿用同一源码和判据从缓存继续，降低到 3 个工作进程并增加内存。
- 确切成员连接进入 Slurm 依赖图，等待 96 块试读成功后才处理四个全域范围。Xiao 原 FITS 的 268,314,513 行仅用于校对文件状态，共同足迹和同身份计数由正式回执给出。

## 2026-12-08 · 冻结证据的论文图和全域别名清单

- 62868684 在 Slurm 成功聚合 631,765 个严格共同光谱对象和 356,164 颗 S82 恒星的真实密度。七份 PDF 与 300 dpi PNG 逐份验收，源聚合和 14 个输出有 SHA256 回执，发布见 reports/v25_paper_figures.md。
- 62868691 成功处理 96 个元数据预选的 NSC 输入块。去除几何缓冲区后含 4,250,825 条归属矩形内发布别名，2,767,741 条拥有有限发布运动。该计量用于规划与母表链接，登记 62869184、62869188、62869192、62869194 扩展 18,110 块，由 62869347 执行原生面积和别名去重。
- 真实 DR4 TAP 返回 J2017.5 及六参数 code 95，也有只有位置的 code 3。用模拟坐标最小核验跨 RA 接缝传播、可靠性布尔与协方差、原生支持掩膜和绘图坐标方向，全部通过。
- 新增一次留出模型验收约定。等待物理组测量、严格身份和暗端回执，未提前采用色项。

## 2026-12-08 · 从完整足迹启动全源与零点研究

- 从上游 3b94c70 建立 experiment-a-v2.5-all-source，核对文件、以前的 Slurm 账本和原始图稿。NERSC 原目录、QSO/HLC 私有验证及四个参考分量可读，PScratch 配额 87.3%。上轮科研结果固定为 54c9ce5。
- 增加同足迹计数、NSC 输入别名与确切成员链接、HLC 暗端候选诊断、形态中性增量拟合、留出星系自由运动和 DR4 真查询。ESA TAP 已从实际 TAP_SCHEMA 确认 `gaiadr4.gaia_source` 的 `astrometric_params` 与 `unreliable_astrometry` 字段。
- 首次聚合作业 62868476 的 Slurm 脚本副本令相对 checkout 错指 Slurm 的 spool，运行 6 秒后失败。改为显式 checkout 参数，保留原作业计费和两项未开跑取消回执。
- 用现有科学汇总渲染并检查 P3 和 P4b。修改银河面标签位置，标注量与分母沿用锁定统计。新版绘图与后续分配详见 docs/running_v25.md。

## 2026-12-03 · v2.4 全足迹交付

- 62494642 与 62495521 在两个不同计算节点完成，退出码均为 0。主分配用时 1:03:36，辅助分配 28:12，独立产出 3,669 个核心响应；合计 14,165 个核心、464,912 个严格共同暗端 QSO，沿用同一签名源与估计函数。
- 回接两档共 689/679 个物理 SDSS run，64 次同步重权的 Xiao 改善区间为 10.9%–14.3%、21.8%–26.1%。北向均值偏移大于已建模的独立与公共均值误差。报告保留空间退化区和 S82 共享扫描限制。
- 全部注册块与最终目录、留出验证、六组 PDF/PNG、公开汇总和资源表已闭合。562 个终态分配共 38.557 CPU 节点小时。运行 v24-release-table.py、v24-public-release.py prepare/verify，经固定允许列表传回并复核 SHA256。发布清单哈希 2a084c2aec9187e43c4358d59a2a6e883281594090c73e94ed7553d8a7a2eed3。六个单页 PDF 均保留可提取文字及字体，六个 PNG 均可解码，并已检查实际图面。
- 更新 README、PROJECT_CONTEXT、PLAN、science_case 和中文报告，历史生产状态保留。逐源目录、参考和验证缓存留个人 PScratch。

## 2026-12-03 · 并行完成群体公共误差

- 原任务 8 分钟写出 1,125 个签名结果。剩余工作可按来源块独立，再由主进程合并 48 次同步扰动。增加从反方向处理同一队列的辅助入口，使用相同原生函数及数据，以原子链接发布，主进程继续使用既有完成缓存。
- 新增 scripts/v24-share-qso-errors.py，py_compile、模拟物理分片发布及签名重用检查通过。在运行说明补充最终目录字段、成员回接和 4×4 单位。最终结论等待真实群体误差与预算核验。

## 2026-12-03 · 最终严格 QSO 与六组主图

- 62493762 用时 12 分 31 秒。1,756,353 个机会光谱中 631,765 个三路严格共同；实际 3 组重复位置的最大 RA 差为 5.68×10⁻¹⁴ 度，竞争和半径判断均不变。62494641 完成暗端、扫描/时基、误差覆盖、空间与 physical-r 独立分母统计。
- 62495032 生成 F3 与 F4。核验汇总、PNG/PDF SHA256 并实看彩色零点与改善地图，补齐六组最终图和中文科学解读。62494642 正在逐核心核算同步公共参考与物理扫描重权区间。

## 2026-12-03 · 跨缓冲区 NSC 已发表位置的数值核对

- 作业 62492837 证明相同的绝对舍入量在较小 RA 上可以跨越当地的一个浮点间距。用完整坐标量程定义固定数值上界（RA 5.68434×10⁻¹⁴ 度，Dec 1.42109×10⁻¹⁴ 度），保留逐候选半径、竞争者和逐值自行检查。将 NSC 重复行检查提前到全目录读取前，并记录最大实测差。3 项针对性测试通过。

- 配对作业 62491905 在全部来源块生成已签名分片后触发重复物理行一致性检查。62492668 在 Slurm 上对所有 NSC 配对分片分组，差异仅出现在 3 个配对组的 RA，最大 5.68434×10⁻¹⁴ 度；Dec、两轴自行、两轴误差和有效性相同。诊断的可选逐例导出因 DuckDB 元组子查询版本不兼容失败，完整聚合已先独立写入日志。
- 跨块合并接纳相邻二进制浮点位置前，逐例检查实际距离与竞争间隔的原有选择完全一致；更大坐标差或任何自行差仍拒绝。新增空表、正常表、哈希和相邻浮点位置/边界回归用例，3 项通过。

## 2026-12-03 · 全域 Stripe 82 恒星评价

- 62486834 用时 16 分 28 秒，核对最终归属与共同恒星分母。62492312、62492314、62492317 完成分层、固定 192 颗星的删扫描试验和 F5。四路共同 356,164，单 run 339；按恒星分布解释适用性。
- 公开汇总逐项 SHA 核验并实看 F5，调查两档 r 锚点的早期位置退出分母。整理中文报告，历史批次和负结果转入 docs/v24_production_record.md 并核验相对链接。剩余全域 QSO 和公共协方差评价。

## 2026-12-03 · 最终产出面积与观测支持图

- 最终源数与 0.025° 和 0.05° 参考/时间积分闭合。62491737 完成固定亮恒星核验。作业 62491943、62491970 生成 F1 与 F6，核对 PNG/PDF、显示图面及去标识汇总 SHA256。全域正式主图累计三组。
- 光谱配对修复 f3aa97c 通过回归测试，作业 62491905 已经运行，原配对与失败回执保留。等待最终 QSO 与 HLC 对照。

## 2026-12-03 · 全域光谱评价支持空的 NSC 对照表

- 配对作业 62486825 在官方 NSC 表的运动有效性检查中遇到 object dtype。仅表头的 CSV 会以此类型读入，两个模拟用例覆盖空表和有行的原规则，包括有效旧分片的 SHA 核验及输入改变时的拒绝。修复只影响配对，沿用同一归属目录。
- 修改 footprint_qso_v24.py；运行 py_compile 和 tests/test_v24_empty_nsc.py，两项通过。验收仍需等待真实光谱配对、S82 与其余成图。

## 2026-12-03 · 完成全域唯一归属

- 全域索引 62486749 用时 2 分 07 秒，18,110/18,110 份索引全部存在。62486751 用时 28 分 16 秒，所有检测冲突桶和数据库 checkpoint 完成。[归属汇总](results/summary/v24_final_ownership_summary.json) 保留 85,860,706 个标准自行解，三类计数闭合，未发现共享检测或重复成员状态。
- 19:01（北京时间），F2 轨迹与 QSO 配对已实际启动。S82 与源数／时间支持作业已获准按同一冻结目录执行。公开回执的本地与远端 SHA256 一致。
- 作业 62489996 用时 59 秒，F2 的 3 个不同对象均回接最终归属 SHA 和原检测。核对 PNG/PDF 哈希与 6 面板实际渲染后公开两种格式，私有成员记录保留于 PScratch。

## 2026-12-03 · 全部来源块交齐，核验归属前产出

- 最后一个低并发分配 62482566 耗时 13 分 15 秒，保留已有 3 块并完成余下 189 块。62479617 的 192 块也全部完成。用 sacct 与注册清单双向核对 51 个已计费来源分配。
- 作业 62489509 在 1 个核上用时 2 分 22 秒。运行 `v24-source-range-resources.py` 完成全样本和磁盘核验，用 `v24-fit-cohort-area.py` 核对两种面积网格。三份去标识 JSON 经 SHA256 逐份核验。18,110 块、95 个完整范围、85,860,706 条归属前记录，全部共同参考和时间支持网格均被已完成来源块覆盖。
- 分块星表与附属源文件占 144.78 GB（十进制）。磁盘核验时已有 18,008 块索引，只余 102 块需要新建。将待调度的全域索引 62486749 时限从 4 小时改为 90 分钟，保留所有校验。下一步核对唯一源数、光谱验证与主图。

## 2026-12-03 · 最终聚合与主图的可复现同步

- 在 `docs/running_v24.md` 修正 QSO 示例的目录与汇总文件名，与实际 Slurm 评价入口一致。增加 `scripts/v24-public-release.py`，限定 13 个汇总、6 对图与中文总表，并给出在本地核对 SHA256 的命令。
- 使用临时合成目录验证整套准备、重复执行和同步后校验。光谱配对版本混用、逐源标识伪装成聚合字段、非标量 HLC 样本数、产物损坏均被检出；轨迹私有身份留在输入目录。最终实物校验等待全域计算与绘图完成。

## 2026-12-03 · 全域索引和唯一归属已登记依赖

- 逐块核对调度账本，尚待签名的 1,257 块均有在途生产分配。Slurm 62486749 在六个父作业全部成功后，以 12 个 worker 执行最终索引和既有索引校验；62486751 依赖该索引成功，按 J2015.5 进行全域唯一归属及共享检测冲突检查。
- 用 `squeue` 与 `sacct` 核实两项依赖、资源和零起始计费。加入这两项运行时限后的预算上界为 45.75/48 节点小时。若生产因内存不足或回执缺失中断，保留已签名产物，核实受影响的依赖后续跑。
- QSO 同源配对 62486825 和 Stripe 82 恒星比较 62486834 均已核实依赖归属 62486751 成功，等待期间计费为零。在报告中把早期 F1 几何图与前代 F5 恒星图的链接固定到已核验的四个 Git 对象，以便和全域最终图并读。
- 另在已计费分配 62477088 的空闲核上为 119 个已拟合来源块补建索引，合计 748,689 条记录、5 条跨块移交。最终目录冻结后启动光谱和 S82 评价。

## 2026-12-03 · 已核验分块覆盖 11,118 平方度

- 从生产账本及 sacct 固定 44 个已结束、实际计费的来源分配。对同一集合运行 `v24-source-range-resources.py --closed-jobs` 和 `v24-fit-cohort-area.py`，在整节点 62477088 的一个空余物理核上用时 56 秒。
- 16,217 块的参考签名、类别加总、两种原生面积网格和同步到本地的两份 JSON SHA256 均通过。归属前有 73,093,673 条全波段记录，0.025° 积分为 11,118.170 平方度，0.05° 积分为 11,115.451 平方度。
- 已更新报告与计划。余下来源块继续在既有调度范围内计算，最终面积、唯一源数及光谱精度等待全域归属与独立评价。

## 2026-12-03 · 高内存来源块单独恢复

- 核对 Slurm `sacct`、worker 日志和签名回执。作业 62474537 用时 7 分 36 秒，主步骤因内存不足终止；192 个来源块中保留了 3 份成功回执。其他三个作业 62472219、62472279、62472280 正常完成。
- 在原分配已结束、同范围无其他在途任务后，登记 62482566 续算其余 189 块，并行 worker 上限由 96 降至 24，内存预算由 350 降至 144 GiB。沿用原参考图和检测；限时 55 分钟，实际恢复以输出回执为准。
- 当次盘点已拟合 14,610/18,110 块、索引 14,602 块；实耗 35.760 节点小时，含已排队上限 45.695/48。继续监测生产与全域归属。

## 2026-12-03 · 统一最终总表的样本与计费口径

- 增加 `scripts/v24-release-table.py`，从最终签名聚合生成中文总表，包含面积、归属前后产出、时基、严格共同 QSO、单独的 physical-r 配对、S82 深度及已结算计费。数据和配对保持冻结。
- 合成输入检验了报告格式、暗端小样本只给计数、排队或重排作业阻止最终结算、不同科学版本阻止合表。实际总表等待全域归属与计算节点的独立评价回执。

## 2026-12-03 · 全部 95 个生产范围已有调度归属

- 14:35（北京时间），按冻结的 18,110 个原始分块逐项核对源回执和最近一次 Slurm 分配。13,647 块完成、13,278 块已建索引，68 个调度范围全部交齐。剩余 4,463 块全部对应 15 个待启动分配。实耗 34.926 节点小时，含待执行作业的保守预约为 47.828/48。
- 两个各需 144 GiB 的共享队列申请等待超过 6 小时。核实均在排队且计费为零，先暂挂两个整节点替代作业，将续派依赖接到替代编号，再取消原申请并核对零计费。两个 75 分钟整节点申请在同一预约上限内覆盖原 384 块和另 192 块密集输入。已有签名回执保留。
- 生产监督继续逐项核对父作业结束时的缺块；在最后一个范围交齐之后启动全域归属、Stripe 82 与 QSO 评价。

## 2026-12-03 · 补齐已拟合来源块的归属索引

- 在已获配的 `62470587` 内以 6 个物理核扫描签名输入。19 个调度范围共新增 1,805 份索引、10,417,062 条记录；其中 136 条移交相邻归属，登记域外为 0。步骤用时 9 分 04 秒，实测峰值约 20.1 GiB。远端与本地汇总校验和一致。[分块索引汇总](results/summary/v24_tailpack_ready_origin_index_summary.json)
- 14:25（北京时间）源拟合 13,348 块、已建索引 13,118 块。用剩余合并批次补齐未签名来源块；最终全域检测冲突检查和外部验收继续等待完整目录。

## 2026-12-03 · Stripe 82 主图的扫描条件对照

- 核查任务书 F5 与 `stripe82_figure_v24.py`，已有汇总含独立 SDSS run 分组，旧图只显示星等趋势。将扫描分组、共同恒星 N 和三路二维相对 HLC 的 P68 纳入同一张最终图，沿用冻结样本与统计；图注解释跨星等的条件差异。
- 以合成聚合测试 PNG、PDF，检查零样本组与分母不闭合拒绝；旧版公开汇总的三个扫描组计数与共同恒星总数相符。最终版图须等待 v2.4 统一目录冻结并完成 HLC 配对。

## 2026-12-03 · 已拟合分块的共同参考与时间支持面积超过三分之二

- 两个原高密度遗留核心各以独立 worker 运行，分别用时 38 分 24 秒和 39 分 10 秒，均成功。原范围现有 192/192 份回执。混合主作业同时完成 960 个普通核心，在 41 分 31 秒后正常退出。
- 32 个终态分配的 12,500 块含 50,736,964 条全波段与 34,273,688 条 physical-r 归属前记录。在当前获配节点复用两套原生支持网格，得 0.025° 面积 8,315.266 平方度、0.05° 面积 8,312.760 平方度。两份公开 JSON 已核对前后端 SHA256。
- 两个早先的辅助步骤在父作业退出时被终止，分别保留 41 和 29 份回执。Slurm 已登记合并重启余下 314 块，共 27.93 GiB；其他辅助缺块继续按原始签名恢复。最后独立目录面积、星表精度和 Stripe 82 对照待验收。

## 2026-12-03 · 两个已获配节点内完成 1,798 块原始归属索引

- 混合节点空余步骤用时 6 分 05 秒，完成 576 块、3,084,192 条记录，37 条移交相邻归属。另一节点在 12 个尚未全部完结的调度范围内只处理已签名且缺索引的 1,222 块，用时 6 分 15 秒，检查 5,779,996 条记录，74 条跨块。两批没有重叠，落在登记域外的记录均为 0。[完整范围](results/summary/v24_mixed_paid576_origin_index_summary.json) · [部分范围](results/summary/v24_first_partial_origin_index_summary.json)
- `sacct` 核实两个索引步骤均正常结束。两份聚合 JSON 的远端和本地 SHA256 一致。生产与评估调度器已在互斥锁内交接；现场核查两个新进程均在运行。仅最终归属使用 `efb5ed6`，其余科学步骤沿用 `0a2af2d`。
- 混合节点主程序实测绑定 48 个物理核。同一分配内从其余 80 个物理核选取 12 核，使用 42 GiB worker 预算继续拟合尚未登记的范围；实际恢复量以分块回执为准。

## 2026-12-03 · 最终归属与外部验证的交接检查

- 检查 `full_coordinate_catalogue.close` 与评估调度器的实际调用顺序，发现旧入口先公布归属完成回执，随后才执行数据库 CHECKPOINT 和关闭。发生写盘失败时可能提前放行光谱评估。将原子完成回执移到成功关闭数据库之后；保留源成员、源索引签名与科学计算。
- 在临时目录装入项目固定的 DuckDB 1.1.3。模拟 CHECKPOINT 中断并验证没有完成回执，利用已有分桶恢复成功。归属和验收调度的 9 个针对性测试通过。部署范围为最终归属步骤。
- 混合拟合节点与另一个新开始的整节点曾试图同时索引同一范围；已有互斥锁阻止了重复写入。允许新索引步骤跳过锁定范围、逐个处理已签名且尚未索引的分块。每批保留实际检查数量与回执签名。

## 2026-12-03 · 首次按实际支持面积核算已拟合进度

- 在正在执行混合源拟合的计费节点上用 1 CPU 运行 `v24-source-range-resources.py --closed-jobs` 和 `v24-fit-cohort-area.py`。按固定的 29 个已结束分配核对 10,943 份回执与同一套参考图，Slurm 计费仍按父分配记一次。公开两份 JSON 的本地与 PScratch SHA256 一致。
- 0.025° 原生几何的参考和时间共同支持面积在这批分块内为 7,120.473 deg²，全域为 12,411.973 deg²。粗网格独立积分得 7,118.859 deg²。全波段归属前记录 41,123,942 条、physical-r 26,777,504 条。空产出分块保留在面积分母。最终唯一源数与有产出的面积仍需全域归属。
- 下一步继续已登记的剩余拟合和分块索引。按已结束批次的实际输入量和计费外推，剩余拟合约需 11.12 节点小时，另计最终归属与独立验证。

## 2026-12-03 · 13:09 北京时间，源拟合超过六成

- `squeue`、`sacct` 及逐块回执核对：10,907/18,110 块已有源回执，8,702 块已有归属索引。全项目实耗 33.254 节点小时。首个放宽逻辑 CPU 申请的常规整节点在 7 分 51 秒内完成其主范围 192 块。与其他范围的时间差包含输入差异。
- 一次续派在成功提交源作业之后遇到 Slurm 计费库短暂缺少新编号，未能接续下一项依赖。保留已提交源作业。修改 `dispatch-v24-intake.py`，只重查缺失的分配编号，等待仍不完整时保持预算检查关闭。独立模拟验证延迟记录、重复编号和永久缺失，现场已恢复新旧作业间的依赖并核实登录侧监控。下一步继续按签名回执生产与索引。

## 2026-12-03 · 整节点实际物理核与并行池核验

- 第二个已获配的主拟合进程实测可使用 128 个物理核，科学 worker 仍为 96 个。快照核对到 128 块、514,858 条归属前记录；另一个 10 物理核池已恢复真实源拟合。首次辅助启动保留了旧的 `-c6` 参数，资源检查在登记源前退出；按全节点步骤重新指定 10 物理核后通过。跨节点数据密度不同，继续按实际节点小时与输入量评估。[实际拟合回执](results/summary/v24_full_cpu_source_placement_summary.json)
- 在运行节点读取 `/proc` 允许的 CPU 和 sysfs 物理拓扑。主拟合的 96 个逻辑 CPU 对应 48 个物理核，18、4、6 个逻辑 CPU 的其他步骤均落在这 48 核内。三秒系统观测约有 50.6 个逻辑 CPU 在忙；该快照仅代表当时的节点和阶段。[实测回执](results/summary/v24_regular_physical_affinity_summary.json)
- `v24-bind-physical-pool.py` 在完整获配步骤内显式选择不同物理核，验证拓扑、实际亲和掩码和超范围拒绝。使用独立的 4 个物理核完成刚补齐的 192 块索引，34 秒核验 292,685 条记录并移交 6 条邻区记录。[分块签名](results/summary/v24_isolated192_origin_index_summary.json)
- `dispatch-v24-source-wave.py` 区分整节点申请的 256 个逻辑 CPU 与 96 个拟合 worker。核验 9 个仍排队的兼容整节点申请，保留原作业、节点数、时限及科学参数。混合单核心和共享节点继续按原申请执行。Slurm 上已接入独立物理主池的提交入口；实际加速比仍需后续数据。

## 2026-12-03 · 12:40 北京时间，按实际输入量核算剩余拟合成本

- Slurm 对 27 个已结束分配核查 10,108 个源回执（55.8%），合计 36,509,854 条归属前记录。相同输入的 physical-r 为 23,551,101 条。两者的增量仍受已完成天区组成影响。[同一批回执和输入量](results/summary/v24_first27_fit_allocations_summary.json)
- `v24-source-range-resources.py --closed-jobs` 逐分配汇总字节、墙时及实际计费，绑定完整冻结输入清单。894.21/2,218.40 GiB 已拟合（40.3%），用去 9.339 拟合节点小时。剩余 1,324.19 GiB 按同样吞吐估算需 13.83 拟合节点小时。另计统一归属和外部验收；源密度和最长单块用时影响估算。
- 复核三个共享节点分配均未启动，使用 Slurm 暂挂新整节点，待三项零计费取消且重查上限后放行。576 块共用 100 分钟预约，原三项分别为 60 分钟。释放的预约余量已安排另 384 块。现有源回执保留。较早的另两个共享节点请求保留排队位置。
- 27 个分配的汇总在共享 CPU 上用时 33 秒，计费 4 个逻辑 CPU；本地和 NERSC 的公开 JSON SHA256 相同。用模拟账本验证零耗时取消、输入单位和参考版本不符时拒绝统计。继续在已付费整节点空余 CPU 建索引，并按实际输入量跟踪剩余成本。

## 2026-12-03 · 全域源拟合过半

- 在已计费整节点内用 4 个 CPU 运行 `v24-index-closed-sources.py`，用时 5 分 56 秒，峰值 RSS 约 5.3 GiB。另 960 块含 2,379,184 条记录，32 条跨块移交、0 条落在登记范围外。累计已核验 7,358 块、24,922,456 条记录、345 条移交。[这 960 块的回执](results/summary/v24_third960_origin_index_summary.json)
- 12:16（北京时间）检查 Slurm 和分块回执，累计 9,255/18,110 块完成。两个源拟合作业在运行，另有待调度的整节点和共享作业。运行中的整节点也用于索引和计数。
- 在 Slurm 上执行 `v24-source-range-resources.py --closed-jobs`。25 个已结束分配合计 8.997 节点小时。8,939 块记录 32,079,202 个归属前解，同输入 physical-r 为 21,088,486。公开回执与远端 SHA-256 相同。下一步继续完成未签名的源拟合和索引，全域归属闭合后测量独立源数、面积及外部精度。[批次汇总](results/summary/v24_first25_fit_allocations_summary.json)

## 2026-12-03 · 同输入全波段与 physical-r 的分块产出

- 用 Slurm 在现有整节点的空闲 CPU 上执行 `v24-source-range-resources.py --closed-jobs`。复核同一 22 个分配、5,591 个分块、原回执集合 SHA 和参考图。两路归属前计数分别为 24,370,040 和 16,877,777。净增加 7,492,263 条；原区及扩展区分别增加 24.9% 与 74.0%。保留扩展区 5 块净减少和 304 块持平。[同源输入计数](results/summary/v24_first22_physical_r_yield_summary.json)
- 按同一冻结队列的科学文件尺寸核查空间。5,591 块的私有科学产物共 40.31 GiB；已建索引的 4,478 块中，紧凑索引和检测认领表约 4.84、1.71 GiB。另计最终归属、临时分区及外部验证。本次 PScratch 使用 17.25/20.00 TiB。[容量回执](results/summary/v24_first22_source_storage_summary.json)
- 第二个 960 块常规任务在 24 分 33 秒内结束，同一整节点的辅助任务完成另一区间的 958/960 块。第三个已运行节点仅补算两块并核对 1,920 份回执，新增索引 3,085,097 条，83 条移交邻区。累计 6,398 个已建索引核心、22,543,272 条归属前记录及 313 条邻区移交。[本批索引](results/summary/v24_next1920_origin_index_summary.json)
- 原密集超时范围的 190 块继续复用。核对余下两份 128 GiB 单任务仍处于零计费排队后，将它们合并到一个 150 分钟整节点，并安排 960 个其他分块共用。另将八个部分完成范围的 496 块尾项与一个原排队范围共用同一已登记分配；核对 1,040 个既有核心的进度。
- 在 `dispatch-v24-source-wave.py` 和 `v24-source-successor.py` 加入已验证的预载入口。按连续性、登记输入量、内存及计费上限打包；用合成调度账本检验间断范围、并发、去重、传统入口。已登记新的 Slurm 依赖后退出旧回调，旧回调计费为零。等待下一批实测回执与全域成员收口。

## 2026-12-03 · 11:37 北京时间，整节点产出及参考图复用验证

- `sacct` 确认首个多范围整节点用时 36 分 28 秒、计费 0.608 节点小时。按签名核验 1,449 个不同分块与 4,085,020 条归属前记录，其中五个主范围 960 块，同节点辅助范围完成 446 块，另有 43 份部分范围回执。部分范围已按实际进度登记续算。[单节点核验](results/summary/v24_firstpack_fit_allocations_summary.json)
- 在第二个已获配的整节点，用一个空闲 CPU 运行 `v24-source-range-resources.py --closed-jobs`；原排队的同项小作业在零计费时移交。已结束的 22 个分配共核实 5,591 块和 24,370,040 条归属前记录。全域当时共有 5,996 份回执，实际总计费 31.653/48 节点小时。[22 个分配](results/summary/v24_first22_fit_allocations_summary.json)
- `verify-v24-source-worker.py` 对三个按输入量预选的核心比较原进程、预载主参考图后新建的子进程与原产物。8,518 个解及全部对照文件逐字节一致，八项源码签名与本地相符。已在真实后续范围使用独立子进程；原计算、筛选和逐源票据保持冻结。三例的耗时记录只代表同节点试验。[验证数据](results/summary/v24_preloaded_source_equivalence_summary.json)
- 已核验 4,478 个块的索引，涵盖 19,458,175 条记录，其中 230 条在 J2015.5 归属相邻块。继续补齐其余源回执和索引，零点、外部恒星及 QSO 评价仍待统一归属。

## 2026-12-03 · 稀疏核心整节点排队与预算核验

- 北京时间 10:47，按 `squeue`、`sacct` 和逐块签名回执核实，已完成 4,142/18,110 个源分块。此时所有源拟合作业均等待节点。实际计费 30.798 节点小时。
- 按已冻结的检测输入量和参考输入内存登记两个互不重叠的整节点作业，各含 960 个未完成分块。第一批把五个范围分组执行；第二批由原生产入口一次处理五个连续范围（14.83 GiB 检测输入，88 个 worker，340 GiB 调度内存，40 分钟上限）。每个 Slurm 分配在计费账本只计一次。
- 10:48 两者均已入队，包括全部在途作业的保守预算为 47.884/48 节点小时。继续核对实际运行、回执增量、退出状态和计费后再安排下一批。

## 2026-12-03 · 全域参考与实际时基的支持面积

- Slurm 分别在两个注册网格上重读 SDSS field 和 NSC CCD 原生边界、冻结组零点和 48 次共同扰动。每个天球采样点使用同一参考分量，两原生坐标轴的参考误差均须 ≤12 mas。
- 细网格的几何交集 13,300.83 平方度，参考合格面积 12,862.03，参考与时基同时合格面积 12,411.97。粗网格对应共同支持面积 12,409.60。核对 9 和 7 个原生分片回执以及同一参考签名。细网格作业明确限制两个并行分片，以适配共享节点内存。[公开总表](results/summary/v24_native_supported_area_summary.json)
- 前 15 个完整源范围的原生索引已核验 2,880 个分块、14,699,352 条区块内记录，169 条在 J2015.5 移交其他归属块；最终全域成员冲突仍须统一核验。

## 2026-12-03 · 盲源拟合前 20 个已结束分配的核验

- 在 Slurm 节点按注册分块核验参考图、源回执及盲选口径。20 个分配累计 7.205 计费节点小时，包括分配内失败和限时退出；3,878 个完成核心，19,176,742 条区块内科研记录。分块和付费分配各计一次。[核验表](results/summary/v24_first20_fit_allocations_summary.json)
- 两个常规整节点的主任务分别完成 192 块。在已有分配内以较低进程优先级处理另外两个不重叠范围，额外保留 140 和 178 份回执。辅助步骤首次运行缺少冻结 checkout 相对配置；核实为零产出后保留失败日志、恢复正确工作目录。节点结束时尚在运行的辅助工作依据原回执续算。
- 计算节点默认 `showquota` 同时查询 Home，其 GPFS 查询命令不可用。改为显式 `showquota -N "$PSCRATCH"`，与登录节点的空间和 inode 数值一致。依赖回调已在计算节点核验并登记下一作业。五项原调度测试通过。
- 源归属待全域收口。已单独派发原生扫描/CCD 的两种积分分辨率，以同一冻结图测量联合参考支持面积。

## 2026-12-03 · 08:08 全域源拟合回执及队列恢复（北京时间）

- 冻结清单 18,110 个天区分块，3,176 个已有源拟合回执。批次结束统计覆盖 2,986 个，另有 190 个来自达到 150 分钟时限的密集批次。两份缺失回执分别对应 13.66 和 14.31 GiB 检测输入，已各自使用共享节点单独续算。
- 通过 Slurm 队列和计费账本核实，旧批次已退出队列，原提交进程已结束。复用现有回执，提交 10 个新范围；当时累计计费 29.707/48 节点小时。依据四次 48 GiB 共享节点作业的实际吞吐，后续普通范围使用共享节点。
- 调度改动限于 `dispatch-v24-source-wave.py` 和 `v24-source-successor.py`。后者依赖已提交源作业结束再触发一次派发，共用锁、配额及预算账本。已核对语法、六组资源边界及首个 Slurm 依赖关系。后续记录实际到账计费、批次收口与唯一归属。

## 2026-12-03 · 全域盲恒星拟合首批收口，按实测内存扩展并行

- 新区单批 192/192 个核心完成，得到 552,612 条区块内记录。旧区以同一新参考图重算 192/192 个核心，得到 706,137 条。两个批次均无失败。使用计算节点核对每个核心的参考图签名、盲选状态和三类源计数；两批分别用时 16.05、14.67 分钟。[新区回执](results/summary/v24_first_new_source_range_summary.json) · [旧区回执](results/summary/v24_first_old_source_range_summary.json)
- `v24-source-range-resources.py` 在已分配节点读取 18,110 个核心的源输入尺寸和参考提取内存回执，共有 95 个注册计算范围。其中一个范围包含估计需 209.14 GiB 的工作进程，原常规 86 GiB 分配无法调度它。已为该范围登记整节点；其他范围按实测输入和内存使用共享或常规队列。
- `dispatch-v24-source-wave.py` 沿用原输入、估计器、调度锁、回执与 48 计费节点小时上限，最多登记十个同时在途的源范围。已检查脚本语法并通过真实生产提交。最终独立源数、面积与光谱质量待统一归属后计量。

## 2026-12-02 · 主参考分量独立留出星系检验完成

- Slurm 62424250 使用冻结的星系身份划分和读出规则，检验 211,808 个对象、4,103,241 条测量，其中 4,101,542 条通过各目标位置的 12 mas 参考误差选择。
- 两巡天均有合格位置的 211,799 个星系，早晚位置差二维 P68 为 134.54 mas。旧区严格共同的 53,923 个星系上，新／旧 P68 比为 1.00355，保留轻微变差。误差单位为位置 mas。[完整检验](results/summary/v24_main_held_reference_summary.json)
- 四分量数值验收后，先提交两个相互独立的恒星拟合范围，旧区与新区各 192 个核心。源级结果及面积在共同历元归属结束后汇总。

## 2026-12-02 · 全域四分量参考零点与协方差验收

- 原生作业 62421587 运行 3 分 4 秒，48 次抽样均从签名检查点复用。主分量归档 SHA 以 `925ab313` 开头；候补作业仍在排队时取消，实际计费为零。
- `footprint_reference_admission_v24` 核验四个分量的组映射、规范、抽样、点值和协方差，166,458 个物理观测组通过。主分量的独立留出星系作业已登记。源级归属、天区零点和恒星质量仍待计算。[完整回执](results/summary/v24_full_reference_admission_summary.json)

## 2026-12-02 · 主参考分量完成 48/48 次同步误差抽样

- 共用冻结的 31,648,327 个参考对象顺序、最终权重和随机种子。原作业给出序号 0–3，独立节点补齐 4–47。并行第 0 次抽样与原生独立求解逐字节一致。
- 原作业在 6 小时限时退出，检查点完整。四个节点各完成 8 次独立抽样，用时 42–47 分钟；其余两个短作业补齐后续序号。两次取消的是尚在排队的冗余请求，Slurm 计费均为零。
- `scripts/v24-adopt-reference-draws.py` 在原生写入进程退出后检查数值输入签名、最终权重、抽样 0、各区间回执、数组形状与有限性。作业 62417340 用时 43 秒，合入 44 个抽样。完整检查点供原有程序统一施加规范并生成参考图。[分段与校验回执](results/summary/v24_main_distributed_draws_summary.json)
- 静态语法检查以及真实归档的只读核验均通过。全域共同参考验收、留出星系评价与恒星拟合仍待执行。

## 2026-12-02 · 主分量最终稳健零点通过独立复算

- 原生与并行两路均完成七次求解。在分量 0 上以 `v24-compare-reference-steps.py --step 6 --robust` 比较第七次求解和最终归档。两轴零点、完整末轮权重、迭代数和收敛残差逐字节一致。该轮均迭代 460 次，耗时 1,689.59 秒和 339.13 秒。[Slurm 汇总](results/summary/v24_main_final_robust_equivalence_summary.json)
- 两个独立节点完成抽样序号 24–31、32–39，分别用时 46 分 39 秒和 42 分 7 秒。编号 40–45 已保存，短节点到时后仅余 46、47 续算。核对原生抽样 0 后才能接入并行抽样，随后做完整留出星系及恒星目录检验。

## 2026-12-02 · 完整主参考分量的并行求解通过首轮逐值对照

- 128 核节点从前三次已签名结果继续，与原生作业独立完成第 4 次稳健求解。两条路径均在 506 次 CG 迭代收敛。
- 对 609,707,301 条测量，使用 `scripts/v24-compare-reference-steps.py --step 3` 核验稳健权重、两轴零点、迭代数及相对残差，数组内容逐字节一致。该轮原生耗时 1,869 秒，并行耗时 273 秒。[计算回执](results/summary/v24_main_ordered_step_3_summary.json)
- 最终权重与 48 次共同参考抽样仍在计算，当前尚无新区恒星自行统计。

## 2026-12-02 · 主分量首个零点解与计算耗时核验

- 主分量 609,707,301 条训练测量的首轮正规方程经过 610 次迭代收敛，相对残差为 9.40×10⁻¹¹，耗时 2,534 秒。原生作业继续计算后续权重更新。
- 借用同节点空闲 CPU，在 27,578,658 条归档测量上按原有累加顺序并行计算矩阵乘积。32 线程和单线程重算同一抽样，分别用时 17.59 秒和 69.28 秒；两组坐标与归档结果的字节完全一致，均为 148 次迭代。[同一节点实测](results/summary/v24_ordered_draw_trial_summary.json)
- 从归档第 5 次权重更新继续计算，独立重算的最终权重、两轴位置、收敛残差和首个预规范化抽样与归档结果逐字节一致。首次使用当前源码回放时，历史估计器签名不符，检查停止；随后定位并使用签名相符的归档数学实现完成核验。[恢复实测](results/summary/v24_ordered_resume_equivalence_summary.json)
- 运行语法验证、独立矩阵检验和求解回放。已在预算内为主分量登记独立计算目录。原生与并行两路在同一轮的实际点值和权重相符后，方可复用后续产物。

## 2026-12-02 · 主参考分量运行与独立抽样序号核验

- 主分量开跑后取消尚未获配的备用导出作业，备用计费为零。主程序已经完成 609,707,301 条测量的数值导出，首次求解的前 300 次共轭梯度迭代用时 1,226 秒。
- 为在需要时把剩余的参考误差抽样分配给多个节点，新增 `scripts/v24-reference-draw-range.py`。沿用原求解函数、物理参考顺序、随机状态和最终权重。程序在独立目录写回执，保留主程序的权重与输出。
- 语法检查通过。借用同一已计费节点空余 CPU，在分量 3 上重算序号 5–8、44–47 的八次抽样，求解结果与原有预规范化结果逐字节相同。两个 Slurm 步骤分别用时 24 秒和 17 秒。[运行回执](results/summary/v24_disjoint_draw_equivalence_summary.json)
- 主分量继续原生求解。最终稳健权重签名后，按实际剩余墙时和在途抽样确定独立节点的范围；以消除重复计算后的净耗时与计费为依据。

## 2026-12-02 · 三个小参考分量完成独立星系检查

- 62398052 在 5 分 59 秒内求得分量 1、2、3 的零点及各 48 次参考扰动。另一个共享节点作业 62402215 用时 14 分 17 秒，复用冻结的验证入口，完成三个分量的留出星系检查。
- 按分量核对模型哈希与验证回执。分量 1、2、3 分别有 12/12、0/3、44/44 个留出星系获得跨巡天位置检验。与旧区严格共同验证源均为零。主分量和全图验收继续单独计账。[汇总](results/summary/v24_small_components_held_summary.json)

## 2026-12-02 · 新旧全域物理参考图闭合

- Slurm 62393119 核验 102/102 个经度边界核心，需重取 0 个。62393294 用时 7 分 41 秒，核验并绑定 18,110 个新旧输入。62393295 用时 43 分 43 秒，完成 64 个分包的跨天区检测去重和物理组连通检查。全局参考图的输入签名与绑定结果一致。[绑定](results/summary/v24_graph_registration_summary.json) · [参考图](results/summary/v24_global_reference_graph_summary.json)
- 4 个连通分量进入参考零点求解，最大分量与其余三个分配至两个独立 Slurm 作业。后续检查 48 次同步重采样、局部支持、留出星系及源级质量。

## 2026-12-02 · 计算节点完成全量输入盘点和参考分包

- Slurm 62384224 运行 `footprint_reference_packs_v24` 和 `footprint_progress_v24`。全量回执中 7,822,783,864 条规范检测、770,948,505 条参考测量，未修复失败核心数为零。分包行数等于提取行数。保存不可变快照，核对本地副本 SHA256；后续核验跨核心检测身份与共同物理组。[输入](results/summary/v24_input_snapshot_15235_summary.json) · [分包](results/summary/v24_reference_packs_15235_summary.json)

## 2026-12-02 · 冻结清单内的最后一批新区检测与参考输入完成

- 对照冻结清单核验 4 个先导和 15,231 个批次核心，缺失、多出、两组重复均为零。Slurm 62383848 用时 37 分 49 秒，完成最后 174 个核心，失败 0 个。[输入核验](results/summary/v24_new_intake_closure_summary.json) · [末批回执](results/summary/v24_tail_packet_62383848_0_summary.json)
- 在调度锁和 48 计费节点小时上限内，以 Slurm `afterok` 登记最终归档审计、全域输入绑定、物理参考图计算。若审计发现需重取的边界，先执行原有修复流程。已全部取得回执的排队范围只需汇总，逐一核对输入、参考哈希后缩短其资源预留。

## 2026-12-02 · 最大缓存核心及内存中断范围闭合

- Slurm 62379236 用时 2 小时 6 分钟，零次归档请求。核对输入和参考回执哈希，113,925,109 条规范检测、9,706,246 条参考测量涉及 3,776 个物理组。共享队列的备份在分配资源前取消。[最大核心](results/summary/v24_complete_cache_62379236_summary.json)
- `sacct` 和 step 错误日志确认一份 22 GiB 分配发生 OOM。利用上述节点的一个 70 GiB 步骤串行补齐 8/8 个剩余核心。按既有回执的进程峰值修订其余排队范围的内存；只余单个轻量核心的一个请求由 94 GiB 降至 16 GiB。[补齐回执](results/summary/v24_shared_packet_62379236_14_summary.json)
- 北京时间 09:23 共 14,934 / 15,235 个新区核心签名。保留 301 个待完成输入和冻结的共同参考、恒星及 QSO 验收条件。更新项目上下文、计划和报告。

## 2026-12-02 · 新区 14,293 个核心取得完整输入

- 在已获配的 NERSC 节点并行运行 `footprint_progress_v24`，从冻结登记清单盘点输入和参考回执。14,293 个新区核心合计 9,454.701 deg² 几何时基机会。公开 JSON 与计算节点 SHA256 逐字节相同。[快照](results/summary/v24_input_snapshot_14293_summary.json)
- 高内存的共享作业排队超过 9 小时后，普通队列先获得节点。已验缓存的 2,509 个分片读完。同节点另一个完整缓存核心生成 1,900,489 条规范检测和 312,357 条参考测量，两个上游回执哈希均通过核验。另 20 个预登记小核心全部取得输入回执。
- 更新 `PROJECT_CONTEXT.md`、`PLAN.md` 和中文报告。继续完成剩余输入，核对共同物理观测组和源级归属。

## 2026-12-02 · Data Lab 原生接口在 TAP 超时期间完成真实核心

- NERSC 62368121 同节点读取固定计数，原生查询成功、TAP 超时。62368642 随后独立复测两路，并取得 208,317 条标准化检测、25,612 条参考测量。冻结抽查的 8 个对象独立取得 36 行，逐条身份全部一致。[回执汇总](results/summary/v24_native_archive_recovery_summary.json)
- 在线取数按真实核心和独立行验证选择接口，为后续批次保留入口、查询和输入签名。恢复调度沿用前次已核实的失败任务清单。未获得科学回执的窗口继续计入缺口。
- 两个首先提交的广域任务都是旧范围重试。为让新范围也能并行进入队列，给既有调度器增加可选 `--interleave-new`。修复刚提交最后一个范围时提前标记调度结束的问题；并发槽已满时跳过配额调用。独立注册范围、预算预留及失败处理继续按原规则检查。
- 运行 `python3 -m py_compile scripts/dispatch-v24-intake.py` 与 `pytest -q tests/test_v24_assessment_schedule.py`，5 项通过。下一步以新范围的真实回执和每小时实际完成数检查吞吐，继续等待最大密集核心。

## 2026-12-01 · 分钟级复查与新增参考分包

- 62363367、62363368、62363369 在三个共享计算节点通过完整缓存闭合输入，69,326,676 条规范检测、9,010,316 条参考测量，均含缓冲区。三个作业都验证了输入签名。
- 62365390 成功核验缺失的真实核心和独立查询的全部 37 行，在线取数恢复。原 96–288 范围密集输入的父作业解除等待。
- 62365449 运行既有分包与汇总入口，核对 11,940 个已签名核心并复用先前分包。在科学报告中记录几何面积、检测、参考与未完成分母。按分钟检查运行状态，后续验收剩余密集核心、在线回执和统一参考图。

## 2026-12-01 · 提高全足迹取数并发，恢复密集区离线处理

- 输入快照为 11,936 / 15,235 个新区核心，累计 12.95 / 48 个计费 CPU 节点小时。Slurm 队列、计费和签名输入分别用 `squeue`、`sacct` 和核心回执核对。
- NOIRLab 取数及独立探测同时返回 HTTP 502。真实核心完成取数并通过独立核验后，普通作业从 2 个逐步放量至 5、8 个，分别以新增 20、100 个签名核心为门槛。每作业 4–5 个 worker，保留原预算和磁盘限制。
- 找到两处密集区调度故障。最大的核心申请 290 GiB，超过共享队列单作业上限。另一核心旧作业退出但未写入签名回执。四个未完成核心的测量页、辅助表与缺测证明均已校验。依据相邻核心实测 RSS，按大小分配 30–220 GiB，共提交四个独立离线作业。Slurm 已接受，后续以回执计入产出。
- 待验收最大核心峰值内存、各核心参考签名与每计费小时完成量。共同参考图和全域自行待输入收齐。

## 2026-11-28 · 实际曝光波及的全部 94 个核心完成核验

- Slurm 62135680 完成限定范围内 5,102,626 条规范检测与 421,298 条参考测量的核查。7 处已有签名输入通过原始行、检测及外部标签逐列对照。保留曝光规则、足迹、输入签名和冻结代码。
- 62135468、62135469 通过既有归档缓存完成两个密集核心，外部请求均为零。一个核心测量众多但实际没有时基机会与参考支持。公开三份汇总，更新科学报告与计划。
- 注册任务累计 4,665 / 15,235 个新区输入已有回执。在线恢复采用小型独立探测及真实核心取数验证；全域共同参考、唯一源数与最终精度尚待生产。

## 2026-11-28 · 以实际曝光范围限定检测身份修复

- Slurm 62125429 对 412,116 次曝光逐一核对仪器和编号，另按曝光索引取齐唯一复用编号下的 508,105 行。受影响的保守范围为 94 个新区核心、0 个旧核心。各项签名保存在公开汇总，原始行留 PScratch。
- Slurm 62122894 首次恢复时，含广角投影实现的 checkout 改变了 DR17 读取签名。使用原冻结读取代码的同源分支 7fb09b7 后，两核心逐行保留 73,529 条 NSC 检测，SDSS 和 NSC 合计 104,153 行，参考 12,022 行。
- 本批快照 4,037 个核验核心、2,636.028 deg² 几何时基机会。新增限定范围重放和原始字段、归一化检测、外部标签、参考回执核验。下一步完成 94 个核心及其他预登记范围。

## 2026-11-28 · 第三次归档恢复后的批量核查

- Slurm 62122894 对 3,921 份输入和参考回执做快照，时基机会 2,547.342 deg²。参考分包已覆盖 3,363 个核心。更新 PLAN、项目上下文及全域中文报告。
- 在运行节点上用两个空闲核补算 16 个小核心，14 个完成，另两个单页输入均触发重复检测标识异常。核对签名归档页，两个核心分别有 59 和 987 个编号对应不同曝光、MJD 与坐标。合并两个缓冲区后，独立对象查询复现固定 24 个编号的全部 49 行、17 个字段。全库仅 1 个仪器／编号组合复用，涉及 81 次曝光。为此增加基于签名曝光清单的身份规则和实际源位置范围核查。以相同物理检测的跨缓冲区一致性、原始行数及坐标不变作为验收。

## 2026-11-28 · 整个预选核心通过真实归档恢复检验

- Slurm 62122459 复用 10 页，新取 20 页；57,486 个有测量对象的 1,156,193 条记录，与两次分条独立计数一致。常规与密集区原登记范围已恢复调度。
- Slurm 62122621 对两个已缓存区域中 11 个和 1 个缺席 ID 分别直接查询归档，均证实零测量；3,242 万条的密集区已获准进入源及参考提取。[直接查询](results/summary/v24_direct_absence_62122621_summary.json)
- 邻区 CCD 辅助信息试验首次读取了已被修订的原输入路径，保留失败回执。改用签名指针，在正在取数的节点上复查：控制区 35 个 CCD 中覆盖 26 个，两个目标分别覆盖 0/295、24/36，已有公共行的物理值一致。停止邻区拼表；两处均已从官方接口取齐并签名。[邻区支持](results/summary/v24_cached_chip_support_summary.json) · [实际取数](results/summary/v24_resumed_auxiliary_62123171_summary.json)

## 2026-11-28 · 用独立参考重放验证三个离线核心

- Slurm 62121813 固定 357,041 条检测，重放的 69,432 行参考 Parquet 的 SHA256 与原文件相同。位置排除的五个控制区共 43,043 个相同 Gaia 身份，完整物理表严格数值验收仍未通过。
- Slurm 62121872 以已签名 NSC 输入补齐三处，共 898,659 条检测、122,359 条参考测量，外部测量请求为零。连同前一次缓存重放累计 3,765 个新区核心。更新计划、上下文及中文报告，继续按原登记核心检验 NOIRLab 取数恢复。

## 2026-11-28 · 为已缓存 NSC 检测保留独立的 Gaia 位置输入版本

- 在原 SDSS 取数代码上增加离线入口，绑定 Gaia 原始行、独立分片重放和足迹三项签名，并要求 NSC 缓存命中。现有源与参考回执优先复用；独立检验未通过时，备选入口无法签发结果。
- 原取数代码版本 `7a68bc0`，编译及合并后的定向测试通过。等待第五核心位置与参考结果，再决定三处候选缓存能否闭合。

## 2026-11-28 · 区分 Gaia 发布精度和参考星系的位置筛选

- Slurm 62121542 用 10 份原始 DR3 CSV 与 26 个位置分区核查四先导。35,524 个源的身份与逐列缺测掩码完全一致，赤经最大差 5.7×10⁻¹⁴ 度。若干误差字段和径向速度最大相差 5×10⁻⁷ 原生单位，四处均未通过预定的完整表数值一致要求。原始值保留。[原始 CSV 对照](results/summary/v24_gaia_original_controls_summary.json) · [转换 FITS 缺测对照](results/summary/v24_gaia_converted_masks_summary.json)
- 核对 full_reference_input 的星系排除仅使用 Gaia 的赤经和赤纬。增加独立区域、相同检测、完整参考 Parquet 的位置用途重放，单独记录其结果与适用范围。亮端外部精度验收沿用旧区已冻结 Gaia 资料。编译及两项定向检查通过。

## 2026-11-28 · 核查 Gaia 辅助表对归档中断的依赖

- 三个未闭合核心已取得 NSC 星表及 chip 元数据。发现共享空间有 DR3 原始 CSV、FITS 与位置分区。Slurm 62121336 的首个原先导有 11,052 个相同 ID，但转换后 FITS 的自行、误差、速度等缺测掩码与已签名验证表不一致。
- 增加仅定位时使用 FITS、物理量及缺测值从原始 CSV 读取的备选核查入口。固定四先导的 ID、缺测、坐标及数值要求；采用前另需原参考分片复现。编译及逐 ID 原始文件、赤经跨零与半开边界定向测试通过。

## 2026-11-28 · 服务中断期间从签名缓存补齐一处双巡天输入

- Slurm 62118755 严格只读回放 728 页、32,423,011 条测量，1,585,599 个归档对象中有 11 个没有对应测量；仍需归档直接确认一组查询。没有重新下载。[离线回执](results/summary/v24_dense_offline_absence_summary.json)
- 62119400 在其余两处已齐较小分页的核心禁用外网；一处仍需核验 1 个无测量对象，另一处完整获得 2,444,624 条规范检测、296,318 条参考测量。共同参考求解继续等待其余输入。[真实结果](results/summary/v24_additional_offline_science_summary.json)

## 2026-11-28 · 完成 3,761 个新区核心的检测与参考核验

- Slurm 62118358 用 2 分 19 秒闭合本轮分包与输入快照，3,299 核心、194,582,460 条参考测量已分包。更新 PLAN、PROJECT_CONTEXT、中文报告及两份汇总。校验完成及剩余核心数合计 15,235。
- 对应时基机会 2,431.987 deg²，已闭合检测数含缓冲区和重复读入。共同参考支持、唯一源数和新区科学比较仍待全域处理。

## 2026-11-28 · 检查密集区末端查询及归档中断

- 62116094 重放 1,147,479 条规范检测及 164,322 条参考测量，分带计数与原方法的 10 个科学文件逐字节相同。新核心另行检验。[重放回执](results/summary/v24_grouped_science_replay_summary.json)
- 62116260 已读完 728 个签名页、32,423,011 条测量；归档对象中未出现于测量的 ID 仍需直接查 meas。同一时刻该查询及独立小查询均返回 HTTP 502。已暂停网络作业，保留原页和输入，登记中断时的 3,761 个双巡天回执。
- 在小内存预取中使用原科学代码的逐 ID 零行查询，高内存任务检查其签名；增加严格只读缓存入口及离线清单核验。Python 编译及 11 项定向测试通过。接续条件为归档实测恢复并完成原冻结核心。

## 2026-11-28 · 在 616 万条已签名测量上核对合并归档计数

- Slurm 62112673 的 2,453 对真实 TAP 分页包含 112,198,590 条记录。前一数据页至下一计数的中位间隔 16 秒，计数至数据页 18 秒，均含客户端和文件写入。
- 两处核心分别有 161,558 和 231,749 个归档对象，整区对象数超过单次返回上限。按赤纬拆开后，独立按对象计数与原先 146 个签名测量页逐对象核对，6,164,598 条全部相符；一处有 1 个归档对象实际无测量。
- 增加可选的分带计数入口，保存每带实际总数和逐对象计数的查询及载荷签名，并在全部测量页闭合时检查缺失对象。原传输继续工作。下一步核验真实生产入口、同源科学产物与耗时。

## 2026-11-28 · 分开核算普通取数并发与密集核心验收预留

- 又一批 192 个核心中，190 个输入已签名，剩余两处分别需要约 1,946 万和 739 万条 NSC 测量。取数时长主要受这些真实分页影响。
- 更新取数调度及运行说明。用户暂挂的末端验收作业保留预算和范围，单独计算可运行批数。定向检查包含优先级、依赖和用户暂挂三种队列状态。

## 2026-11-28 · 八个独立扫描的空源表通过官方 SAS 复核

- 在已计费的 Slurm 62110645 上，按冻结的哈希顺序选 8 个不同 run 的真实空 field。官方 DR17 SAS 返回 8/8 文件，8 份 SHA256 与共享镜像一致，源表均为空。更新报告、取数说明及去标识回执。
- 62110643 只剩一个归档下载核心时，复用空余资源完成参考输入分包和一处已齐分页的 318 万条 NSC 测量。当前有 2,787 个核心、171,632,158 条含缓冲区参考测量已分包。[分包快照](results/summary/v24_reference_packs_at_dr17_closure_summary.json)

## 2026-11-28 · 修复优先预取命令入口

- 62114778 在参数解析处退出；工作函数接受签名清单，命令入口漏登记对应的两个选项。补齐参数并从真实模块入口验证帮助与缺配对参数错误。未发出科学查询，26 秒分配保留在账本，原清单继续接续。

## 2026-11-28 · 依据实际 CCD 测量密度提前安排大核心

- 同一 36 GiB 工作步内有 5 个核心各需取回 964 万至 1,941 万条测量，实际物理 CCD 计数在对应范围给出的估计为 1,070 万至 2,060 万。常规批次保留既有签名，19 个未完成核心已移交分段取数。
- 在尚未到达的普通批次中，按已冻结的 CCD 计数选出 20 个预计至少 800 万条的核心，提前分批预取。科学处理仍按每个核心的真实分页数。增加清单 SHA、原序号和唯一性检查，原辅助查询测试及定向检查通过。[资源估计与选区回执](results/summary/v24_priority_dense_scheduling_summary.json)

## 2026-11-28 · 定位 29.022 平方度几何机会缺少早期位置的原因

- Slurm 62110645 复查 148 个空核心的 6,712 次原始 field，59 个仅有空扩展、87 个有数据但目标范围内无原始位置、2 个仅有同 run 未通过的 14 条位置。全部合格早期位置数确认为零。两项审计使用已计费共享作业。
- 保存空核心统计和双巡天输入快照，更新报告、上下文及计划。当前 3,533 个新区双输入核心、2,245.665 deg² 时基机会。源数等待共同参考与唯一归属。

## 2026-11-28 · 辨认原始 SDSS 文件的空扩展

- 真实零行核查在某些无数据的 FITS 扩展上遇到缺少 NAXIS2。沿用冻结读取器对空扩展的语义，独立核对 NAXIS 为零且载荷为空，继续保留非法结构错误。用无轴 HDU、零行表及有行表核验；重新检查原 148 个核心。

## 2026-11-28 · 新区 DR17 早期位置全部核验

- Slurm 62110640.1 复读 218,269,398,318 字节，15,235/15,235 个核心通过 SHA256 和行数核查，136 个双路径核心一致，148 个为空。步骤历时 658 秒，借用既有分配；备用作业排队时取消，零计费。发布去标识总表并更新科学报告、计划和上下文。
- 增加零行核心的定向核查入口，分别统计候选 field、实际位置、区域内位置和 RUN_PRIMARY。完成语法检查及五类判据测试。双巡天批次 96–288 已签名 173/192，实测同时读取的 5 个大核心各有 964 万至 1,941 万条预期测量；剩余分页移交低内存取数与独立规范化。

## 2026-11-28 · 同节点完成两个巡天的不同阶段

- Slurm 62110745 的两个 SDSS 步骤合计处理 3,380 个核心、197,304,258 条缓冲区内检测。并发的双巡天步骤完成 31/32，剩余约 1,845 万条归档测量的核心移交共享队列。原整节点历时 1,220 秒；计费包含中止的工作步骤。
- 更新报告、上下文、计划与三份实际回执。新增 DR17 覆盖核验入口，按实际注册核心检查暂存或正式输入的签名、CSV 字节和行数，两路同时存在时须完全一致。完整性与零早期检测核心数等待真实 Slurm 核验。

## 2026-11-28 · 真实输入恢复与 6,144 核心的早期测量

- Slurm 62109842 在一个节点以 128 个工作进程完成 222,295,817 条含缓冲区的 SDSS 检测，19 分 02 秒释放。复用该节点的两个独立步骤核对 32 个对象的 299 条测量、17 列逐值相同；此前中断的 14 个分页全部取齐，得到 679,818 条规范检测和 97,892 条参考测量。恢复判据使用实际完成的步骤、原清单及两份输入签名。
- 当前全域新增区共有 3,381 个双巡天输入完成。公开汇总、中文报告与计划已更新。下一份组合分配将并行处理 3,072 个早期输入和 32 个双巡天区域。另一次附带的密集元数据读取随大作业退出，继续由专用预取作业接续。

## 2026-11-28 · 分页超时后的对象索引取数

- Slurm 62109394 的 TAP 恢复核心读完 7/14 个测量分区。下一分区的空间连接计数三次超时。保留已签名分页，对该类读超时用相同空间条件查询对象 ID，再直接按 ID 独立计数和取测量。真实核心须核验先前完整页的 17 列再补齐；13 个定向回归通过。

## 2026-11-28 · 真实接缝复现与长扫描零点检查

- Slurm 62109394 在固定相邻核心上独立重解两种投影，复用同一批星系、物理组和 48 次扰动。128 颗固定成员恒星的两轴中位变化小于 0.003 mas/yr，64 条重复轨迹全部复现。共同参考、生产与评价调度器已接入通过验收的版本。
- 364,387 条独立测试位置的旧零点转移诊断中，长 SDSS 扫描的差异大于单个 NSC 曝光。公开两份去标识汇总，更新计划、上下文和科学报告。最终全域解仍需按实际连通关系重新验证。

## 2026-11-28 · 将密集核心的辅助查询移到小内存阶段

- 62105824 在数百万条已经分页的真实测量读完后，因 CCD 计数接口失败退出。新增可选预取：先核验与正常生产完全相同的 CCD/亮 Gaia 查询及缓存，才能申请该核心的大内存计算。已完成的测量分页复用，规范化仍核对各页内容；查询参数的定向测试通过。

## 2026-11-28 · 超出 TAN 范围的实际参考连接

- 同一参考模型可以直接复用旧区源解。核对原代码、实际组模型全集、输入、选择、配置、原目录归属签名和源内容后链接科学行，只在预定子样本链接 r 对照。统一归属后再作光谱评价。修复了相同图心不同投影时亮 Gaia 预测的转换；6 个定向测试通过。真实接缝重放由 Slurm 62108046 执行。

- Slurm 62107337 在 1.11 亿条冻结训练检测上核对连接 0、2，球冠角距下界 85.947°。登记共同立体投影、48 次同步扰动与实际旧源、接缝、留出星系的验收规则。投影、误差、角度和原生支持的 20 项定向测试通过；真实数据重放单独验收。
- Slurm 62106659 的四个真实核心逐字节复现 205,198 条 SDSS 早期检测；62106662 以八个工作进程在 620 秒内预取 192 个核心、11,696,077 条含缓冲区记录，后续直接复用。

## 2026-11-28 · 已取参考数据首次连接旧参考分量 0 与 2

- Slurm 62106518 在 75 个已签名分包、151,586,331 条参考测量上找到连接。包含旧分量 0、2 的候选物理组集合达 47,172 个。旧分量 1 仍单独连通。该结果需要全域重复、竞争与最终剥离审核。
- 保存连通性计算源码，新增对实际旧参考训练坐标的球面角度界限，以及沿每条连接边要求至少 10 个不同参考身份的敏感性核查。单图 85° 准入仍由物理几何决定。两项数值/数据库小样本测试通过，真实角度测量待计算节点回执。

## 2026-11-28 · 3,380 个新区双输入核心与 2,143.26 平方度时基机会

- Slurm 62106517 用签名清单复核 2,011,934,648 条规范检测、236,890,554 条参考检测，均含 halo，另有 263 个未恢复的核心。新增 558 个核心对应两份完整快照间的 113 分钟。已完成输入逻辑字节 1.363 TB，中间情景剩余 3.50 TiB。
- 更新中文报告、项目上下文、计划、取数与参考分包统计。公开部分无逐源和逐检测行。105 个分配按 AllocTRES/实际时长累计 3.984 计费节点小时。先做离线参考连通及 DR17 早期输入校验，再核对归档小查询和真实核心。

## 2026-11-28 · 限制归档不可用期间的新分配

- 两个实测 HTTP 502 事件中，多个进程在不同核心重复遇到同一上游故障。新入口在一条真实查询耗尽重试后，使用同一官方接口做独立微小索引计数；两者均返回 502/503/504 才暂停新取数。局部计数差、表内容问题及单个异常数据查询仍按核心记录。
- 修改取数回执与调度入口，保留原始失败状态、实际接口及分配；同一恢复版本每分钟最多一次额外探测。已启动的离线科学任务继续。8 个定向回归通过，服务恢复需要小查询和一个预选真实核心的回执。

## 2026-11-28 · 两个归档入口同时中断，先处理共享盘上的 DR17 早期位置

- 62100666 在完成五个密集核心的预取后，11 个核心的官方 TAP 计数或数据查询失败。62103006 上的独立小索引计数对原生和 TAP 均返回 HTTP 502。暂停分配新网络任务，保留成功分页、来源和失败回执。
- 新增独立 SDSS 早期位置暂存入口，调用冻结的 DR17 rerun 301 field 选择、r 位置和相同的球面筛选。在相同矩形、缓冲区、数据镜像、实际 field 文件、读取代码及 CSV 内容通过核对后，归档恢复时可以直接复用原始字节，减少重复 CFS 读取。
- 修改 SDSS 读取和输入组装，增加私有签名及有界 Slurm 入口。语法和 10 个定向测试通过。四个已签名先导须逐字节一致，再预取尚未完成区域。参考分包与时基分母的离线回执独立推进。

## 2026-11-28 · 2,822 个新区输入的签名快照

- Slurm 62103418 实测 1,821.268 平方度时基机会、1,740,813,386 条含缓冲区规范检测，尚有 151 个核心保留未修复的失败回执。共享缓存修正为 144 个核心补入 28.93 GB，全部成功输入共 1.180 TB 逻辑字节。
- 2,275 个核心、148,214,515 行参考测量已完成离线分包。97 个已登记分配实耗 2.939 计费节点小时。已复核备用接口和正常生产回执，常规与密集核心接续运行。目录源数待共同参考和全局归属完成后统计。

## 2026-11-28 · 密集核心实测及共享缓存字节核算

- Slurm 62101428 完成 20,949,815 条规范检测和 2,253,546 条参考测量，科学工作进程峰值 25,559 MiB。分页预取完成后，按需申请的大内存分配耗时 1,187 秒、实计 0.0412 节点小时。
- 该核心的修订输入通过符号链接复用原分页。核对发现原回执只计入 9,864,789,563 字节，新入口仍使用的 4,259,417,666 字节分页没有计入预估。修改进度汇总，单独列出共享分页，再按一次实际输入用量外推。历史回执保留，科学输入及拟合定义一致。
- 6 个相关测试通过，涵盖原始输入、修订输入与重复统计。下一份 Slurm 快照使用修正的口径。

## 2026-11-28 · 修正排队任务的预算预留

- 实际 Slurm 账本中，一个 56 GiB 单线程任务在排队时只申报 billing=1；已分配的 31 GiB 单线程任务实际 billing=18。按排队的 billing 值估算会少计尚未发生的承诺。
- 统一调度账本在排队阶段采用提交时的保守 CPU/内存上界，获配后使用实际 AllocTRES，结束后按实际秒数结算。排队本身的实耗仍为零。用这两条真实请求形状、取消及不同内存单位做回归，两个调度测试通过。

## 2026-11-28 · 衔接最终目录的统一验证

- 将现有 QSO、HLC、亮 Gaia、面积和六组图件入口接入同一 Slurm 计费账本。各任务等待其实际私有回执；全局归属完成前不提交验证作业。不同网格分辨率使用各自的原生分片清单。
- F3 从同一 QSO 聚合读取两轴中位自行，与径向 P68、尾部和实际分母按星等对应。包含空档的合成绘图检查已生成 PDF/PNG，仅用于验证渲染。
- 修改生产调度、运行说明，新增验证依赖测试。语法检查及 8 个依赖、QSO、参考面积相关测试通过。全域的误差和源数仍待真实目录闭合。

## 2026-11-28 · 完整核心通过官方 TAP 同值验证

- Slurm 62100408 使用空缓存，对预选的最小正参考先导独立计数、分批取数、标准化和参考提取，耗时 173 秒。115,330 条标准检测、25,069 条 SDSS 记录在内的七张科学表逐字节一致，14,470 条参考测量的 Parquet 也逐字节一致。
- 保留原始归档失败记录和已签名分页，启用通过验证的计数 TAP。常规取数与密集核心分页均已接续，在一致输入及全域物理参考上拟合。

## 2026-11-28 · 更新全足迹取数分母

- Slurm 62100170 核验新版取数快照。2,515 个新区核心的时基机会为 1,656.049 平方度，规范化行数 1,578,779,381，参考行数 194,016,718。两个行数均含缓冲区重复。还有 12,720 个核心待收齐。
- 更新公开输入与参考分包汇总、项目上下文、计划和中文报告。通过计费账本核对 79 个分配，累计 2.421 节点小时。原生接口简测仍返回服务端错误，官方 TAP 同步和异步计数已响应。用完整先导核验传输恢复。

## 2026-11-28 · 归档恢复回执和离线参考分桶

- 修复后的分桶在 NERSC 完成 1,859 个核心、139,901,424 行参考测量。部分物理连接检查含 59 个分包，三个前代参考分量仍各自独立；全域连通和零点待完整输入。
- TAP 的四种科学记录同值检查通过，随后完整空缓存先导的首个对象 COUNT 在三次读取后超时，尚未通过全核心验收。新取数分配继续保留。原生与 TAP 通过轻量查询单独检查。
- 为恢复后的批次保留旧失败记录、有效科学回执和所有计费。新传输的重试按明确的恢复标识单独计数。合成测试核验旧回执复用、恢复后首次重试和同作业重复调用，均符合预期。

## 2026-11-27 · NOIRLab 接口 502 与官方 TAP 同值检查

- 一个批次 166 个核心的原生接口失败全部为 HTTP 502，小型常量与索引查询同样失败。暂缓六个待取数分配及批量提交，已签名数据保留。另一个密集尾段的预取遇到相同错误，保留已完成分页。
- Slurm 用官方 TAP 的独立 COUNT 和数据查询，与原生签名缓存按物理键比较：37,144 条测量、16,722 个对象、207 条 CCD、2,693 条 Gaia 记录的全部字段及缺测值逐值相同。增加可选传输及查询来源记录。广域恢复前在独立空缓存重放一个完整先导。
- 参考预分桶出现空 Parquet 分片将首列类型推断为整数的问题。保留所有分片签名并核对文件尾的行数，仅非空分片参与拼表。全空组与空分片在首位的情况通过回归测试。13 个相关测试通过。

## 2026-11-27 · 按实际页数处理极密核心

- 一个旧版批次到墙时后剩余 16 个核心，归档对象的 ndet 合计最高为 3,932 万、3,242 万；当时最大已完成核心有 1,262 万规范检测，单进程峰值 25 GiB。暂缓该段原 40 GiB 重试，其他批次继续。
- 增加低内存逐页预取。使用相同 SQL、行数、校验和及核心锁。页完成后，极密核心独享按实测行数预留的内存，在原科学提交中独立完成标准化与参考提取。待极密核心签名后再放行普通批次。
- 测试更新了半开区间对规范赤经表达式的检查。预取与旧入口的查询序列、返回测量一致；11 个相关测试通过。真实输出须以原科学目录的输入及参考回执验收。逐页接续用 4 个进程、8 GiB；大核按实取行数单独装箱，最多三项并行，全部签名后自动恢复原分配。重复轮询、完成交接和避免重复提交已用合成调度回执核验。

## 2026-11-27 · 保留密集尾段所需内存

- 2,005 核心实测的单进程峰值为 21,440.6 MiB，超过最初给单核尾段设置的 16 GiB。调度改为读取签名进度汇总，尾段至少保留实测峰值的 1.2 倍，本次为 26 GiB。缺少实测时保留原批内存。
- 已核验单核心、7 核心及完整 10 进程申请；7 核心旧版重试仍使用 28 GiB，原有运行继续。

## 2026-11-27 · 归档经度候选全数闭合

- 两进程在 815 秒内补齐最后 7 个核心，既有 95 个直接复用。Slurm 随后完成全部 102 个实际输入的归档对象及用到的 CCD 核验。没有发现需因经度重放的输入。公开汇总与报告已更新。
- 全足迹共同参考在全部核心取得回执后，再核实该结果与最终输入版本的对应关系。

## 2026-11-27 · 密集核心取数接续与资源分配

- 96–288 序号段到达墙时，实有 112/192 个核心完成。另一段已有 185/192 个。多个调度进程争抢同一空位时，后续新批次曾先于待恢复老段获配。
- 取数调度改为按同一登记顺序分配所有后续批次，版本边界保留旧输入绑定；185/192 段最多请求 7 个进程、28 GiB。四种登记段与余量组合通过，完整工作量的默认内存保留。

## 2026-11-27 · 2,005 个新区签名输入与经度实测

- Slurm 的全足迹输入盘点得到 1,392.314 deg² 时基机会、12.869 亿条含 halo 规范检测。累计计费约 2.07 节点小时。另有 80 个取数失败尚待恢复，查询上游出现 502 或超时。
- 共享分配的空余线程完成 900 个核心、90,616,765 行参考预分桶。经度审计检查 95/102 个候选核心，已核验者中归档对象或实际使用 CCD 需要重放的核心数为零。其余 7 个已登记重试。
- 更新全域报告、计划、上下文及三份公开统计。下一步恢复缺页、验证剩余经度候选，继续既定全域生产。

## 2026-11-27 · 登记全域目录的 Slurm 接续

- 物理图完成后按真实分量规模装箱，只有输入数值数组、身份排序、图心、组和 48 扰动的种子一致时复用归档参考。随后核验共同零点及留出星系、拟合固定归属范围、建立源索引并核对全域归属。总预算与取数调度共用。
- 合成参考绑定与源归属阶段转换通过，真参考扰动等价性使用已完成的 27.58M 条测量读出。源拟合等待全域数据。

## 2026-11-27 · 首段 96 个核心恢复闭合

- 超时父作业已签名的 93 个核心直接复用。仅恢复剩余 3 个核心，27 分 58 秒后全部 96 个闭合，最后一个密集核心交付 3,008,220 条含 halo 参考测量。
- 最终 Stripe 82 配对一并绑定归属回执、生产清单 SHA 和最终源数，以便和 QSO、面积及主图核对同一版本。错误登记拒绝的回归与原有匹配测试共 5 项通过。

## 2026-11-27 · 固定留出星系的跨图同源比较

- 真实 Slurm 作业 186 秒完成三分量 1,250,253 条旧留出星系检测的原生支持及坐标转换，1,249,472 条通过旧参考门槛。逐检测结果保存在 PScratch。
- 旧比较要求图心相同。全域增加物理组后图心可改变，现新增对照按前代真实留出检测、参考星系和物理组取交集。在旧图应用各组偏移并转换回 ICRS，再按新图表达；两版分别核验 native 12 mas 支持。跨零、改图心、旧弱支持及新检测退出使用合成样本验证。原有 v2.2 读出继续保留。

## 2026-11-27 · 真实参考分量的并行扰动验收

- Slurm 重放前代 27,578,658 条测量的完整物理分量。4 次扰动在串行、四进程与归档之间逐字节一致。串行 95.44 秒，四进程含检查点 45.06 秒。父作业 197 秒、10 个计费逻辑 CPU，折合 0.00214 节点小时。冻结点估计、gauge 和正式的 48 次物理星系同步抽样继续沿用。

## 2026-11-27 · 全域参考图按取数回执接续

- 增加共享预算锁内的取数完成、经度复核、必要恢复、联合登记和共同图调度。首批 96 个核心的两小时父作业到时，其中 93 个核心已有签名回执；其余 3 个用保留缓存和 3 个进程继续。完成过的核心自动跳过。

## 2026-11-27 · 同步参考扰动并行候选

- 大参考分量的 48 次扰动使用同一固定权重 Schur 矩阵。增加 POSIX 共享只读内存的并行调度，每次扰动恢复原随机数状态。冷求解、混合断点恢复、独立分量只读导出及参考图测试共 8 项通过。用前代最小完整分量的 4 次真实扰动检验数值和资源后再选择并行度。

## 2026-11-27 · 新区前一千个签名输入

- 新区 1,129 个核心、881.484 deg² 时基机会、747,216,374 条含 halo 规范检测。Slurm 累计 1.067 个节点小时，取数错误未修复数为零。已启动较低内存的后续批次及跨零几何清单优先取数。剩余资源情景及范围见 v2.4 科学报告。

## 2026-11-27 · 提前闭合跨零归档核验

- 已有几何审计列出 102 个需比对非标准经度或跨零 halo 的核心。用同一已签名清单和批处理锁优先取其中的待办输入，正常生产会复用其回执。命令解析与模块编译通过。参考输入已装包 516 个核心、40,606,005 条含 halo 测量。

## 2026-11-27 · 核对参考分量的球面覆盖判定

- 在距离共同图心各 84° 的两个合成赤道位置，原候选图心偏向 −45°，错误给出 85.76°。使用最小欧氏范数约束求球冠中心后，两点均为 84.00°。对跖位置仍拒绝，全量测量的 85° 核验继续执行。
- `tests/test_full_reference_graph.py` 的球面覆盖、真实角距换算与参考数值导出合成测试共 3 项通过。此项适用于需要重选图心的分量，真实全域图的跨度等待参考输入闭合。

## 2026-11-27 · 闭合面积的计量口径

- 某些历史输入回执中的 `sdss_measures` 为标准化前行数。遇到缺少标准化 SDSS 分项的回执，按已签名检测表实际巡天计数。含重复归档的口径回归及面积测试共 4 项通过。
- 真实边界、时基、参考支持与最终源归属使用同一套两级积分网格。保存签名的细网格支持点，避免重复执行多边形空间连接。跨零度及部分占据核心的合成测试通过，3 项。真实交付面积等待全域参考图与目录闭合。

## 2026-11-27 · 降低全域取数内存占用

- 一个已签名真实核心的离线双进程重放，749,479 条检测和 9 份科学文件均逐字节相同。取数峰值 1,746.3 → 1,116.7 MiB，耗时 58.0 → 60.1 秒。第一次选中不同经度 SQL 版本的历史核心后，离线约束拒绝缺失查询，随后按实际输入 commit 选择，未重新联网补数。
- 914 个新区输入核心、733.455 deg² 时基机会、584,037,435 条含 halo 检测；324 核心的参考包具有 28,586,346 条含 halo 星系测量，局部连接预检保持前三个物理分量分离，最终共同图等待全数闭合。保留新范围的实测分层资源情景和公共误差读出入口。
- 下一步在尚未开始的批次使用通过字节核查的取数代码，核对实际计费与内存；监测已签名缓存并继续原冻结科学流程。

## 2026-11-27 · 先验冻结全域质量评价口径

- NERSC 整理回执核验 196 个已闭合核心、11,793,633 条含缓冲的参考测量。全域输入的下一次签名快照为 646 个新区核心、527.234 deg² 时基机会。
- 全域源冻结后，F3/F4 及表共用同一份光谱配对聚合。空间色标、最低共同样本数和误差覆盖定义已固定。亮 Gaia 控制沿用实际观测历元的五参数表观位置，仅在最终成员与权重核验后计入盲目录质量。
- 模拟严格分母、20% 改善、双向匹配、正定误差与亮端身份退出已检验。PDF/PNG 绘图入口通过合成渲染。真实全域精度和亮端符合数等待目录归属闭合。

## 2026-11-27 · 参考输入复用与 Stripe 82 位置竞争分母

- 全域物理检测按相同 DuckDB 版本和同一 detection ID 哈希分桶；变更核心另计，保留跨 halo 冲突。小型回归核对行数、分桶、损坏检测与双向匹配的六个互斥结局，5 项通过。
- 首次将整理程序放入临时 overlay 时缺少同版本取数模块，作业在导入阶段退出；改为完整独立工作树执行。已完成的输入保持签名。下一步核验实测整理回执并继续全域取数。

## 2026-11-27 · 固定恒星的早期扫描敏感性

- 四个核心、每档 96 颗；全部检测重现原解。最早/全部 run 均合格；两档全部减最早的外部差值 P68 为 +0.35/+2.15 mas/yr，两项配对对象区间均跨零。补充了真正单 run 的星等分母。
- 确认 481 个新区输入、400.078 deg² 时基机会。按 CCD 负载分层更新取数费用与空间预测，原 9 条失败均有成功回执。核验全域验证的冻结入口，在模拟边界和已知投影上通过 4 个竞争关联/原生支持测试。

## 2026-11-27 · Stripe 82 冻结前代盲目录四路共同恒星

- 全 106 个 NSC 经度分片闭合，合并负经度补充后按物理 ID 核对唯一性。真实 HLC 时基机会 395,368 颗（旧域），严格同源 108,435 颗。22–22.5/22.5–23 两档均测得较小差值 P68，23–24 仅 1 颗。
- F5 已按去标识聚合渲染并核对。4 路共同中的单 run 仅 90 颗；固定按区域、扫描数、HLC 星等与身份哈希抽样，对同一源冻结全部晚期检测，仅改变早期 run 数。

## 2026-11-27 · 移动恒星几何分母与前代参考复核

- 完整 HLC 母样本中，1,282,801 颗具有几何交叠，1,282,342 颗具有实际时基机会。全域经度疑项涉及 102 个已登记窗口；本次有签名输入可核对的 12 个均闭合，其余随取数继续核验。
- 在原有 51,706 个已解物理组和三个分量上复核实际零点基准、48 抽样及组间唯一性。新增按冻结范围装箱的源拟合入口，避免沿用历史图心作为任务分区。13 个参考、求解、资源/目录针对性测试通过。

## 2026-11-27 · 全域观测机会图

- F1 由 18,544 个赤道坐标格的真实积分生成，三区面积闭合，15 年联合时基 5,526.288 deg²。已检查 PDF、PNG 和本地渲染。140 个已取数核心的时基机会 124.555 deg²。
- 修复重复生成进度表时误读自身汇总；实测 Slurm 回执完成。27 个父分配当时已用 0.1494 计费节点小时。早期深场输入峰值约 48 GiB/父作业，使用共享内存分配；同步继续 S82 外部对照。

## 2026-11-27 · Stripe 82 逐星观测机会

- 全表核实 2,562,792 个 NSC 负经度对象，范围 −8.972° 至 0°，Stripe 82 对照补入 68,922 个归档对象供双向位置竞争。保留原始和归一经度及签名，检查历史签名输入。
- 为 HLC 恒星建立逐历元真实扫描和 CCD 多边形的时基分母，外部比较逐分片核验输入，保留归属矩形、几何交叠和时基机会三种计数。计算节点已提交几何测量，实际匹配数量待完成。

## 2026-11-27 · 首段已签名取数面积

- 计算节点按实际核心回执闭合一次快照。70 个新区输入中的时基机会 62.979 deg²，72,423,967 条含 halo 规范检测、12,068,694 条含 halo 本地参考检测。最终源数与面积等待全域联合参考和归属。
- 对物理键和两档原生面积的图表数据可复算。全表查询发现 2,562,792 个经度在规范区间外的 NSC 对象，按分片继续核验真实位置及历史缓存。公开运行说明列出已采用的作业入口、计费与恢复方式。

## 2026-11-27 · 赤经边界回执修正

- 计算节点重读失败核心的原始查询缓存，15 个越界 object ID 在数据库中的 RA 为 −0.142 至 −0.111°，全部在目标左界 −0.06° 之外。原生字段跨零 OR 条件与空间子分片的圆锥共同造成错入。将原生经度先规约至 [0,360)，回归包含 −0.25° 和 360.7° 等反例。
- 已完成者保留回执，受影响输入在独立修订目录复算。全表清点非规范对象，经修订的 S82 验证只合入通过唯一 ID 核验的补充条目。

## 2026-11-27 · 启动广域取数与共同参考准备

- 全表 CCD nmeas 分度带计数，按实际时基面积估算新区约 47.52 亿 CCD 测量。首批 96 核心已启动；后续批按 Slurm 实际计费、队列、存储余量调度。跨零度一核心的归档 ID 不一致已隔离，待比对原始计数缓存。
- 共同参考入口校验并复用旧分片。源拟合支持全域冻结后再接光谱，完整 4×4 和原有三类成员标记保留。聚合报告已记录几何、恒星母样本及实际分母。局部回归在临时目录加载项目固定 DuckDB 后通过 11 项。

## 2026-11-27 · 冻结全域几何清单

- 0.025° 积分得到共同几何 13,300.829 deg²、时基 12,729.390 deg²，其中冻结旧矩形外 9,991.662 deg²。0.05° 对照时基面积相差 1.889 deg²。15,235 个新区矩形含细网格遗漏的狭窄边界和外包络空区。1,750 行 CCD 缺少合格几何或时间。全表物理 CCD 键唯一且非空。
- 四个预选核心已取回数据并抽取参考。新增原生参考检测为 74,862、0、18,211、14,470，零参考的核心继续保留，待物理组联合图核查。最大先导进程 RSS 约 1.10 GiB。新增动态批处理入口和 detector nmeas 负载审计；S82 身份与 run 敏感性读出共用冻结母样本。

## 2026-11-27 · 取数边界与恒星身份

- 完整赤经覆盖需要跨零度取数，修正半开经度条件、分块计数经度及近极区 SDSS 预选。新区参考提取可在没有历史分片时记录真实新增输入。
- 新增按几何签名、四个天空分层选择的取数先导和 HLC 双向唯一对应代码。相对 HLC 的差值共用母样本和星等。语法检查和三个针对边界、归属、双向竞争的合成测试通过；真实比较等待外部历元表核验。

## 2026-11-27 · 全域观测库存与 S82 母样本

- Slurm 实取 V/141 完整 HLC 8 个 FITS，CRC/SHA 与 3,700,548 行相符。原 FITS 无 TUNIT，以论文表 5 与式 3–5 核查 clipped 东向单位 arcsec/yr。先签名规则再构造恒星母样本 1,282,809；全 Stripe 的母样本尚待与主目录机会及共同身份相交。
- 412,116 次 NSC 曝光（三仪器）和全部 24,416,997 条 CCD 元数据按计数下载；首轮发现中心越界与占位值，5,211 行另存并用实际顶点处理，776 个规范分片有计数及 SHA。两档分辨率计算原生 SDSS 扫描与实际 CCD 球面边界。
- Xiao FITS 切片的字符串类型差异触发 bytes 比较告警，停止该子步骤，保留已完成的两档几何；更正为显式字符列比较并改用独立恢复目录。已有原始结果不覆盖。

## 2026-11-27 · v2.4 全足迹启动

- 读完新对话和任务书，fetch 核实 85e7040 与远端一致，独立分支与 PScratch 工作目录建立。九项验收列入 PLAN。
- 只读核查旧 S82 分片与结果目录均空、原 Xiao FITS 存在；定位 CDS V/141 的完整 HLC 八个分卷。新增原始 HLC 与 NSC 全域曝光清点入口，数值计算在 Slurm，下载/输入回执留 PScratch。
- 原 v1.9 几何入口有纬度、窗口覆盖率和面积终止条件，不能用作完整足迹清单。先核验元数据及实际取数成本，再调度源拟合。

## 2026-11-27 · v2.3 科学收束与交付

- 主目录0320f59/15858226解与g支线9a7d7db保持；计划及最终绑定SHA复核未变，无扩区/参考重解/新g或形态系数。
- HACKS三场191376条PM取得并先冻结质量/身份，严格共同0；不要求CORRFLAG的机会层5个地面交集也无r20–23，未声称暗星HST精度。
- 八预选核心2128源完整两轴保存协方差分解闭合至7.11e−14，SDSS约75%条件方差；800亮端条目按真实field/exposure/CCD/band归因，不用于暗端验收或新校正。
- 40全部读出32条件轨迹/8退出；13场1通过接框架；真实信息12/40（正控10/10、退出目标2/30），实际采用0。300空0接受、95%上界0.9936%；300移动注入孤立49/150、邻源55/150信息通过，邻源68%剖面覆盖16%/20%，孤立bias区间不支持0.5masyr。24整run留出/21位置来自10对象4物理run，公共误差不除sqrtN；9次同步扰动非线性检查保存。
- 通过条件分支停止415，新增拟合/认证均0。注入PSF负翼非负近似(中位1.54%)、条件晚期采样、未认证场诊断域与每轴profile/局部椭圆近似均如实说明，不冒称绝对精度或目录完备性。
- 274测试通过；四张实际PNG已逐图检查，修复HST图例遮挡并补覆盖说明；公开仅18具名产物及同步SHA，无逐源/像素/HST个体。含失败/取消资源0.076324计费CPU节点小时(4上限；15父分配：9完成/5失败/1取消)，最终账本含全部父分配，step不重复。取消actor UID仅从公开副本删除。
- 更新PROJECT_CONTEXT/PLAN/README/稳定AGENTS、中文报告、实际运行方法及预登记执行差异，保留旧负结果/失败/所有私有回执。下一步优先早期位置/邻源及恒星零点转移证据，不扩大当前像素路线或生产。

## 2026-11-27 · v2.3 启动/冻结

- 完整13场回执纠正早先按日志片段误报的“全失败”：004623-1-0324实际34训练/8留出、每轴中位−1.60/−4.62mas、P68=40.85mas，1/13通过；其余12场样本支持不足。此前“均不足/均失败”不成立，以完整汇总为准。640例全部完成（含1弱数值退出），真实40信息门12/40、实际接框架+信息0/40；300空位置0接受，孤立/邻源注入49/150与55/150信息通过。邻源覆盖严重不足，孤立bias区间不能约束0.5masyr，因此不扩415；非以零场支持错误理由停止。
- 274全测试通过；62085663完成八核心2128个冻结误差预算（最大协方差差7.11e−14）及800亮端控制，主源码/参考图/目录不改。HST去CORRFLAG条件的质量层也没有20–23地面r交集，不能用放宽flag凑暗恒星精度。

- 62085587登记300独立空位置+150孤立/150邻源同深度移动注入，实际保存516结果后，弱源剖面搜索将PSF多项式外推到切块无支持范围而退出。修复为有限核完全无覆盖时点源模板严格为0（不加运动先验/不改门槛），原成功结果通过精确旧实现/模型/晚期输入签名兼容复用，余124恢复；无支持PSF回归加入，失败成本保留。

- 62085263的3个真实像素先导实际计算完成（正控出现条件定位信息），随后公开摘要因保留cases键被隐私检查拒绝；私有结果保留，改为仅公开计数/耗时。4项聚焦测试通过，包含单早期历元不可识别PM及无PSF支持不产生假信息。完整40+300空源+300同深度注入/留run62085587已运行。
- 误差分解62083976约25分钟仅完成2核心；逐源码确认每源重复构造全核心观测组/索引。新增每核心缓存、仍调用原H公式且每核心首源逐值比对原H，不改主源码、权重或科学结果；保留已完成签名核心，受控终止旧分配并恢复余下，失败/取消成本计入账本。

- 13场独立接框架均未达到预登记训练15/留出8要求，不降低门槛；像素定位信息与正式采用分列。3项像素/协方差针对性测试通过。62085121冻结40晚期唯一成员后，在一个无校准星场的占位(0,0)图心处退出；修复为显式缺校准机会，不使用无定义的接框架平移。原失败计费、已冻结晚期输入保留。

- 62083895完成26个真实位置的Python空间PSF/官方C独立形状验收（仅新副本将C输出类型改float，原源码未动）；冻结严格HST层三场均0个合格地面交集。质量审计指出CORRFLAG1极少（13/34/42），其余误差和时基支持充足；需对raw/corrected与flag语义追加只读审计，不把无交集直接解释为HST整体无用。
- 8核心误差/亮端归因b8d0742已提交；不改原拟合。13frame像素接框架门槛在看质心残差前冻结：训练/验证物理身份分离、仅常量平移和同对象bootstrap；接框架通过不等于暗端测心验证通过。

- HST62083592已成功冻结三场外部身份/质量/拥挤/位置漏斗；evaluate在读取任何地面残差前因错误假定v1.9根找不到continuation manifest退出。改从v22已签名计划entry.fit直接取同源Xiao缓存，避免推测路径；质量冻结不重跑/不改，独立恢复evaluate，失败成本保留。

- 新增有限像素似然数学层：每frame真实空间PSF，正flux/局部背景剖面，4自由状态与每独立早期run 50mas潜在偏移，晚期位置一次；完整1D剖面区间/多初值/同步共同偏移响应。2项针对性数学测试通过（flux背景、自由运动和公共平移只改位置不改PM、剖面覆盖）；尚待真实frame/校准/注入验收，不称恢复暗星。

- 62083282恢复首段完成：三个HST实际epoch为2010.7/2009.2/2009.4，NGC5466 header零点SE0.015/0.016是统计项，论文总0.030/0.031另含Gaia0.026共同系统项；采用总项不重复相加。13个实际psField/gain/dark/row-time均取得，row时刻斜率约0.026322秒/像素。先导含失败累计快照0.00226节点小时。
- HST实际RMSSKY/SATFLAG字段已核验；外部质量/全HST竞争/双向唯一与拥挤门槛在读地面残差前冻结，新增prepare→evaluate分开的验证接口与原2D协方差分解。

- 首段62083030完成三个HST bundle/schema后在SDSS header JSON写出遇到Astropy COMMENT对象类型错误；未读取HST逐星残差，无科学结果受影响。header统一保存非注释字符串并补HST主HDU真实参考历元，原下载复用，失败计入v23预算。

- Slurm首段62083030已取得NGC5466/5272/5904官方HACKS目录（27053/69303/95020条），三场是HUGS公开中心与现有真实核心几何的全部交集；此处尚不评价逐星自行残差。HST与外环母样本分列，质量/混叠冻结后验收。
- 新增冻结H/权重的二维误差来源分解及v23独立sacct账本，源科学代码不修改；含投影混合/交叉项/置换等价的最小数值回归。首frame/schema继续，像素恢复规则已预登记，不事后按目标调参。

- 完整读取最新GPT Pro审阅和用户八步，git fetch/同步核验，建立experiment-a-v2.3-faint-star-validation（0320f59）；原v22/g支线不改。NERSC认证有效/PScratch可写、队列空。
- 新goal逐项对应八步、4节点小时、HST外部身份/相对绝对分离、最多8核心、像素信息/注入/空源/留run及有条件415扩展。docs/faint_star_protocol_v23.md预登记科学判据与停止范围，尚无实测新结果。
- 读取v22报告/方法/科学汇总和实际源H/参考/NGC/像素机会代码；官方HACKS中央场另建母样本，不能替代415/40外环。SDSS简化WCS缺高阶畸变，需独立同场接框架验证。
- 下一步：Slurm首段真实HACKS覆盖/schema、13frame噪声/PSF/行时刻元数据；冻结质量后才解封残差。

## 2026-11-27 · v2.2 全域源更新与科学收口

- 全部科学阶段闭合：62052901完成八格历史×run统计和2875派发/源/索引/3参考图/NGC恢复SHA核验；所有28父分配终态，sacct折算4.541417CPU节点小时含失败，B保守0.448485已含总额；存储当前175542952960字节/79866文件，后续有界du实测93496 inode（含目录），非峰值或inode配额。
- 八格严格共同分母闭合：新增597单run21–22为12737，P68 6.612对Xiao6.373、改善−3.74% [−5.12,−2.38]；22–23为2490、0.44% [−2.28,2.53]。普通区负结果保留，不能由累计单run改善替代。
- 完整中文报告、PROJECT_CONTEXT/PLAN/README/AGENTS、方法/私有布局/恢复文档更新，协方差修复/点值/成员选择三条证据分开；七幅实际PNG逐图排版核验，独立参照色标及1−P68比值不变。主聚合29MB+无损完整gzip14.6MB+精简科学入口，所有公开聚合审核；最终发布清单与git提交另记。
- 原62049478全QSO阶段成功，随后旧NGC缓存类型错误导致父FAILED；修复6b0301b的62049478.6完成，最终SHA未变。保留失败记录，不重跑科学源/QSO。269全测试与真实全域/NGC/身份/协方差验收通过。下一步仅建议有限早期位置/源类绝对转移研究，本轮不扩天空或采用g项。

- 全域QSO800draw汇总已生成：旧287864全部可计算；21–22固定113063的P68 6.552→6.524、22–23固定20917为7.948→7.896，主要收益为单位/误差覆盖修复。新盲严格共同109971/20257，相对Xiao改善15.08%/24.70%。新增旧/新区×单/多run的穷尽8格只读交叉汇总，回答先前普通新区负结果，保持同一冻结QSO/统计定义且不改方法。
- 原完整聚合117MiB，保留精确原JSON的lossless gzip；公开主JSON的全部全域/条件分层完整保留，仅空间单元给出点值与中位/改善区间投影，完整空间尾/椭圆/计数区间在压缩附件；原数值及样本均未变化，公开检查通过。

- 6b0301b的269全测试通过。62049478.6九核心NGC恢复成功：7275完整状态/J2015.5/正定/48同步参考重建通过，最大数值差5.19e−13；6471亮端P68 5.0004→5.0032mas/yr，197暗光度组与亮端参考的均值差仍显著且不作成员真值；415光度母样本仍37/212、0/203。QSO全量统计继续，原8183d6d驱动未来NGC步骤已知旧类型错误，最终以6b0301b恢复回执为准并保留失败记录。

- NGC与QSO独立并行真实读出62049478.5：九个冻结核心全部拟合后，旧JSON协方差列表乘浮点权重报TypeError。修复群体均值读取时转float64数组；缓存往返对照保持均值/独立项/同步公共项逐值相同，公共误差不除sqrtN。只影响后处理，不改源科学实现或正在执行的QSO；原失败日志/计费保留，使用新代码快照恢复NGC。

- 62049478全域归属/连续性完成：15180270精确成员+354358双向唯一改成员；旧/新未连接91330/323598，0跨核改成员连接，保留非恒星真值的解释。全部2875 QSO源池完成，完整统计/NGC继续。
- bd71f7d实际只读r星等汇总通过：旧聚合字段全部逐值相同，21–22为4470522解、22–23为1823219（源r与光谱r分母分列）；只同步5个具名聚合并通过公开检查。初版Aitoff色标/标题碰撞经实际渲染发现，改专用色标行；后续待完整QSO图逐图核验。

- 全域归属实际完成：15858226保留/旧15625958，净232268；21外部边界另存、共享检测/成员重复/冲突均0。为回答暗端产出，最终只读汇总补实际源r星等×类别×单/多run计数，显式区别光谱QSO的独立r分箱；不改检测、选择或点值，待同一Slurm分配验证。

- 全2875核心源检查已完成：62047827为1776/1776、62048367为1099/1099，均0失败/0未派发/0资源回退；最终科学归属和QSO读出仍待收口。NGC物理分量/图心处理的268全测试通过，后处理使用独立8183d6d快照，源科学实现未改。

- 两个北天调度域62047827全部1776核心检查完成、无失败/无未派发；0域62048367继续，原慢核repeat_rich成功后已按签名复用。全域归属/QSO尚待完成，不把origin阶段当新增认证面积。
- 最终索引流只接收“全部真实目标组”定义及源/组映射签名一致的回执；937个既有索引均绑定当前源版本、无陈旧索引。固定NGC辅助读出改按真实物理组确定新分量，旧Gaia apparent预测在必要时转入新chart；保留每源完整ICRS状态/协方差与同步参考响应。RA0跨图心位置保真测试通过；全真实NGC读出待执行。

- 只读缓存池真实12大核心全部SHA不变，核验阶段1.995秒/292MiB；首次探针因缺项目cwd在配置读取前退出，源码/缓存未变，修正启动路径后验收。新拟合保持每核心独立，三实际分量14197解的全状态/协方差/成员/权重和控制/QSO产物解压逐字节相同后，才采用预载模块的独立fork启动；源科学代码f7916c4未改。两批继续，不引入新校准参数。
- 62041938的18个及62046332的24个在算worker均正常完成且逐文件SHA核验，再受控释放原分配；repeat_rich含6152395检测/旧22662解，尾部为实际CPU计算，未当失败丢弃。62047827继续1+2，0域恢复分配另记实际ID。
- 完整v2.2质量尚未读出前，补固定>20mas/yr及>3形式sigma尾统计，与原>5mas/yr描述性幅度区分；新计数不用于筛源或调参。生产回执同时登记极慢核心数量/最长worker时间，不用中位掩盖少数重复场成本。

- 243/454真实源成本回执通过纯调度验收，最大RSS/预留0.6903；0域预留比原中位0.357。暂停旧0域派发，9个在算worker全部正常完成并逐文件SHA核验后释放62041280；62046332复用同一科学实现和所有完成签名。265全测试通过；恢复前实际累计2.97480计费CPU节点小时、B保守上界0.44849，非最终账本。

- 654个完成源回执显示多数源拟合RSS远低于参考入口阶段预留，最大单源27.25GiB。提出纯调度恢复模式：磁盘CSV/旧目录体量的上界先经≥50同实现真实回执验收、保留80%安全界并可回退；签名物理组分派不再重复扫描CSV。源科学实现与既有缓存键保持原样，2项安全门槛/拒绝变化输入回归通过，待真实资源验收后才用于新分配。

- 实际源码核对形成v2.2方法说明：参考选择为NSC r形态≤0.85+SDSS星系/隔离/排除组合，不伪称逐字复用2025星系标准；源类别相对同轮legacy-r，跨版本连续性单列。只读生产汇总在真实3核心工程库运行通过。

- 新增只读生产回执汇总，明确origin漏斗、不同分量检测应用、最终接受源条件误差和资源分母；不把联合更新净增数归因于单一球面/权重/支持改动。聚合分母回归与语法核验通过；完整科学版本前262全测试通过。

- 流式光谱源池的3真实核心282原身份/282盲身份全部数值字段与物化版本一致；当前读出另外登记真实original/final owner，以冻结624新核心任务单分旧2154/新增597deg²，避免按origin误分内部边界源。
- 统一最终地图为NSIDE64：源/误差/夜数由原始接受源直接重新聚合（不平均NSIDE128中位数），QSO不足5的已占据像素单独灰色；NSIDE128继续数据组织。固定身份按真实图心角分协方差/B1/重拟合及共享参考项，质量失败保留。

- 索引改为逐条解析签名JSON数组，只保留原源成员与新紧凑字段，避免同时装入两份完整目录；新旧3真实工程核心的science/claims/old Parquet逐字节相同、改成员内容相同，单进程峰值约266–287MiB。
- 先结束旧索引step62041938.3，完整保留index-materialized-attempt-98e6439，再用4worker/32GB流式版本从源签名重建索引；主拟合继续。QSO源池也仅保留实际光谱slots，避免后处理相同全表内存风险。
- 修正留出年汇总的旧“object interval”实际按检测重采样命名；独立导出改按物理训练源整体重采样，原回执不改。60.51°新增1317个重现源位置P68源区间49.83–54.62mas；4源小组区间31.86–188.87mas，明确样本不足。

- 最终索引62041938.1的4worker/16GB独立step OOM，主源拟合step继续。部分大核心索引含完整源/旧源/claims，原索引峰值估计不足；改2worker/48GB重读签名回执恢复，已完成点值及索引不覆盖。失败step进入同一父分配实际账本，不重复计费。
- 3真实工程核心的最新全归属/全光谱身份/共同QSO/相关误差椭圆汇总端到端通过；工程数值不计新增科研面积。

- 全域native参考/扫描/CCD时间机会已完成：名义2751.446404deg²，细网格全band2728.590311deg²、r2353.596186deg²；粗细差0.092343deg²。不是提取完备性或空间零点认证面积。
- 三代表核心整年隔离验证完成：53.29°新独有347中306重现；60.51°1431中1317；26.17°257原独有中256仍重现，保留新质量门槛的真实退出，不能判作假源。
- 当前两源生产分配62041280/62041938，按内存及源输入派发；最终索引4worker同步检查完成源，旧点/协方差/成员不覆写。
- 251全测试通过；新增相关PM误差椭圆、未分档光谱身份及重复目标按源重采样的专门检验。全域源/归属/最终QSO尚未完成。
- 下一步完成全源、全域唯一性/连续性、固定NGC与QSO、统一图及最终资源账本。

## 2026-11-26 · v2.2 完整覆盖更新启动

- 三完整图独立留出位置稳定：分量0/1共同19876/18304星系，P68 142.752→142.733 /136.501→136.278mas；不是自行精度认证。884分量2初步核心完成，最终真实目标组派发62041280/62041938运行。
- 3核工程全局归属/检测冲突与QSO源池完成。留出年首次实际运行暴露非r输出缺tangent_state接口，e090404修复后同原身份/测试年重跑；主目录不受影响。
- 独立g支线9a7d7db已推送；B1–B5及条件邻源方向证据完成，唯一相对颜色候选不采用。C官方13掩膜及40冻结对象完成。
- 继续全源拟合、native足迹面积/留出年份与最终目录收口；科学局部负结果保留，当前无新增天区。

- 3完整图及各48同步draw全部完成。冻结40对象掩膜读取13/13真实field，无缓存20中15有多可用run、合并孔径SNR代理中位5.45，不认证质心。
- 新节点启动在Home charset_normalizer导入的_path_stat停留；faulthandler实测，非科学拟合。access.request改为实际联网时导入requests，缓存路径不加载网络栈；249全测试通过。已完成输出保留，停滞分配计费进入资源账本。
- 全域源目录收口加入跨核物理成员≥60%双向唯一连续性，固定共同源不删质量退出；新增2测试通过。

- 其他完整参考62039734并行0/1已进入48draw；原分量2源批62039805实测约12GiB RSS、连续成功后按签名复用提高到32 worker。新源尚待全域实际物理组派发、归属/冲突与QSO收口，不将当前分量2初步目录当最终结果。
- 已实现训练年物理隔离后旧/新联合竞争、完整相关留出误差和实际CCD/native支持；247测试基础内新质量/跨核/公共参考相关性回归通过，真实远图心检验待参考。
- B补充元数据已选w220_090_00_00/w140_090_82_10（34/39有几何支持重复夜），用原始同星位置且不输入Gaia运动；额外运行在已有计算分配内，以-n1/--resv-ports=0/--network=no_vni解决普通Python任务的重复驱动/端口预留问题。此前端口探针及30秒终止尝试均保留。

- 241全测试通过；球面缓存三核11380个真实源全部成员/point/IRLS/4×4逐值相同。首完整分量验收公开aggregate已同步，完整更新仍执行中；不宣布全域完成。
- 首完整分量62039600验收成功（15743留出星系，133.409→133.323mas位置P68，3源核心全部4×4及固定QSO保留通过）；62039698因srun默认两个任务争写DuckDB失败，明确salloc/srun均-n1后62039734继续其他两图。
- 62039746球面缓存三核真实逐源等价已通过，批派发子进程使用__main__模块名导致启动失败；立即停止受影响源批，未改科学输入，固定深模块名并加连续启动失败断路，失败账目保留。
- 完整分量留出入口62039535因CLI component/number形参名不一致在科学读取前失败；修复显式参数调用并保留失败账目。
- 三核cProfile主耗时为球面索引反复RA/Dec回转，改逆投影齐次单位向量和缓存检测向量，球面距离/门槛不变；先合成+真实同成员验证再扩全域。
- 全域剪枝闭合：263695627唯一参考测量、184570652训练行、3完整分量（83120327/73871667/27578658行）；旧保留49018组均仍可解，新SE前51706组。2688新增可解组尚不等于目标处native支持。
- 最小完整分量2最终IRLS点解已收敛，48同步draw接近完成；3核工程剖析、g条件/102配对/元数据审核62038508已完成，准备独立读出。新增完整分量留出星系入口，固定1/64物理对象hash抽样并严格同检测比较旧/新。

- 62038110分桶去重已完成64/64，唯一物理参考测量263695627，逐桶native位置/误差/组/holdout冲突检查通过；继续物理曝光去重与全图剪枝，尚未完成新参考point。
- 源诊断完整4参数Jacobian进入ICRS斜率信息和独立/参考误差来源，新增非零自行远图心回归；NSC外部比较沿用deltamjd>0及有效发布误差，非DESI Xiao不纳入。

- 62036896全2875入口完成：318694317含halo参考行，1750398729规范输入；相对旧入口增加54126/退出2106170（均含halo分母），worker合计22475秒，最大单worker25.0GiB。
- 62037821全量row_number去重在DuckDB24GB限额OOM，非输入/数学失败；完成的跨参考身份冲突阶段为0。保留原graph尝试，改检测ID哈希64分桶使同身份始终全局归并；原坏身份检查只读复用，完成分桶签名恢复，不改选择逻辑。active_pairs两阶段计数避免大型distinct聚合。

- 239本地测试通过，含跨RA共同半球元数据选心、完整2D Fisher及IRLS阶段恢复。若新连接合并旧图，先核验实际投影范围；旧域未变化时继承原图心以减少模型混杂。
- 62037412固定QSO追加先导在B1调用前因漏导入old_influence失败，未写新目录；补全显式导入后独立恢复，不影响原三核成功试验。

- 62037151三核源工程回放完成（2996/4136/4248 origin-core解）；NGC40覆盖/完整单扫描目录与13幅真实r frame均可读。20无缓存者全目录仍0/20在1角秒内；其单曝光孔径SNR代理中位3.31，正控8.01。未核验内部像素mask/测心偏差，不计新增自行。
- 为防参考稀少核心被误跳过，源派发改从实际目标物理组确定分量，不按本地参考星系入口。保留原点值/IRLS/H/J/旧common的B1固定QSO协方差对照与无新参考支持退出；全域参考尚未解。
- B支线experiment-b-v2.2-stellar-g-mechanism/a8fec5e独立运行62037358；只冻结历史系数验证，不向主模型加入DCR。全域输入62036896已完成2187/2875（快照）；保持dd96567输入签名。

- 62037022完成三真实小图、每图最终权重point及48个同对象bootstrap与独立显式白化设计的49次比较；最大offset差1.17e−8/7.00e−9/7.84e−8mas，通过1e−3mas数学门槛。该作业随后NGC字段二次FITS切片因Astropy3.8环境内部列缓存长度不符失败；改显式分列detach后恢复，数学产物保留不重跑。
- 新增完整球面/2D源入口，逐检测native参考支持、全4×4/同步公共传播、ICRS Fisher斜率杠杆、原/物理r控制和固定旧盲QSO质量退出保留；待真实小图源验收，未派发完整新目录。

- 236本地测试通过；真实小图工程62036919完成三分量全部48draw，未冒称全参考域。新增独立显式白化同权/同bootstrap验收入口，接续执行。
- 全域入口62036896进行中。数值导出保留按物理参考身份排序的索引及签名、精确不同参考数；全图参考的native支持逐检测传播，不在底层丢失可求解组。
- NGC约40对象按旧退出类别和固定身份hash登记，先完整单扫描目录与真实great-circle footprint；必要frame仅作SNR/像素机会，不冒充已完成质心或掩膜认证。

- 首3个真实参考入口62036857完成（单核1.98–2.43秒），采用球面参考且保留原物理对象hash训练/留出；全2875核入口已派发，复用相同dd96567代码和成功签名。
- Schur全二维内核、外存去重/连通与数值导出、局部ICRS12mas支持已实现，4项新数学/图测试通过；全域参考尚未解。
- 初次62036814因Python3.8无新DuckDB wheel而触发源码编译，取消；62036842因Numba缺Python3.8 importlib_metadata回移依赖失败。改固定可兼容二进制wheel并在PScratch独立runtime补全；未修改原环境。两次失败回执/资源保留。

- 完整读取用户v22_codex.txt（445行）、完整Pro审阅（330行）及最新对话消息；建立A1–A7/B1–B5/C/形态附表/图/资源交付逐项goal与登记。
- git status/branch/fetch/log核实75a7abf与远端一致，建立experiment-a-v2.2-full-coordinate-update；原生产与v21只读。
- NERSC认证有效、squeue空、PScratch可访问；不要求Home/HPSS。科学计算仅Slurm，48总预算及B≤2小时登记。
- 下一步：真实球面参考入口/全域连通图；小图等价与首完整分量资源验收后，同轮继续既定范围。

## 2026-11-26 · v2.1 坐标一致性与暗源影响完成

- A–F实际数据、中文报告、四主图及方法/复现/资源记录完成；原6faabde/2751.446deg²/15625958解只读，无扩区或下一轮完整生产。完整参考三图仍待数学等价的内存受控实现及预算，不能把有界解当全域修复。
- 固定21–22 QSO524，1sigma54.6/60.1%→B171.6/70.4%；B2P686.283→6.172。22–23仅67对象，6.397→6.100；东NMAD/部分尾不改善，分母与区间保留。固定源B1形式误差退出123、B2退出117，固定评价不删。
- 14个分配含62015775失败，实测billing/256折算0.02773872节点小时；候选含共享后处理上界0.01082，均低于5/1。版本空间快照约1.48GiB、6009文件（非峰值，末次整理可增加小型公开材料）。232测试、四图目视通过。下一完整更新源阶段实测外推与三全图参考历史成本分开，条件规划22–46、48余量，未擅自分配。
- `git fetch --all --prune`、分支/远端与gh用户核实，公开目标为experiment-a-v2.1-coordinate-consistency。公开仅代码/科研文档/聚合/图；末次敏感与签名核对后提交同步，具体版本由git历史及发布回执保存。

- 原7479全历元新增与7254训练新增已按物理成员连接：6687连到唯一新增训练、63连到原训练、729无训练检测；其中2203连接对象有留出位置。不能把2707/7254直接套到7479。独立LS处理形态：训练新增5524 PSF、1327 REX、399 EXP/DEV/SER、4无唯一位置；9019原训练哈希对照8413 PSF。非PSF是源类/混叠代理，不等同错误恒星率。
- 单零组gauge探针找到0，不构成参考系缺失。源码核实归一化实际为每分量NSC组point中位及逐draw公共模式，发生在12图平面mas SE选择前；补充实际gauge审计并废弃单固定曝光假设。边界试验一直固定旧外部offsets，未改其gauge。

- 16核B3完成：70120旧源→70351同二维质量→72109球面候选，条件于旧C0且原0.8形态。唯一候选全集留年竞争：90255原+7254新增；新增2707重现，原/新均未被额外竞争夺走；1211个10sigma目录深度机会中1139重现，内部像素掩膜未认证。
- 外部LS形态首读出全缺失，追查为文件名p025被误解成2.5度，实际为25度。修复并新增合成FITS回归；保留原竞争/CCD审计，独立补读固定新增成员形态，不把实现失败写成数据缺支持。

- 62016076三核B3完成：远图心60.5度在同二维权重下8687→9838候选，近图心不变；新球面SDSS–NSCr候选边14318条、原边丢失0。62016271复用先导继续16核。
- 62016244有界参考三核／48配对draw完成，边界固定且不冒充全图。6471固定亮星Gaia五参补取成功，K恒等式最大1.72e-7；同组匹配NSC2510红蓝位置对北向31.08mas，SDSS331对北向−1.26mas。完整条件、公共组与年周视差分开，非生产颜色修正。
- 唯一候选补验证62016379按原阈值、旧几何执行原+新增训练源全集竞争、独立CCD多波段多年份元数据和LS morphology。共享图像及缺内部有效像素掩膜显式记录。
- shared_interactive不接受sbatch，提交被拒且无分配；改用既有salloc流程，不改QOS/账户。

- 62015531完成16核固定成员B1/B2（70119登记owner代理；实际固定样本见汇总），复用3核先导。62015775在元数据导出被公开汇总防泄漏规则拒绝：schema使用保留键rows；改为schema_records，失败资源入账。未修改科学数据或绕过检查；B3尚未启动，下一作业先跑球面3核。

- 62014996登记真实3图头：(176.05684,30.76750)、(177,0)、(0.20657,8.05867)，7366/20892/20760物理组。近／中／远先导2.12/26.32/60.51度，16核含9个NGC缓存核心，选区未读新自行表现。
- 新增analytic前向Jacobian、完整2×2测量传播、物理球面索引、GLS/Mahalanobis及同一损失IRLS；原默认调用不改。10数学测试和全229测试通过，包含相关误差、RA边界、高赤纬及同模型变坐标。B1将旧common逐值保持，独立sandwich与C/w解释分列。

- 完整读取最新Pro审阅及用户附件，从6faabde建立experiment-a-v2.1-coordinate-consistency。旧分支与远端一致，原生产解冻结。
- 源码核实缺少输入前向协方差与广域角距离度量；先测B1／B2／B3，不将整体QSO收益替代物理一致性。v20候选验收缺项改列待完成，倍率拆4／12／5／0。
- 登记A–F目标，总5节点小时，候选补验证目标1；先元数据与3核先导，再按实测扩16核。NERSC认证有效、队列为空，PScratch v20缓存存在。
- 新增coordinate_inventory按实际图头／元数据预选；下一步数学内核及Slurm先导。

## 2026-11-25 · v2.0 A–H证据链闭合

- 16登记核心真实回放和候选试验完成：91,181原成员全保留，增加7,479拟合候选；测试年全部NSC目标band先切除，训练新增7,254中2,707内部唯一留出重现，四位移负对照15/9/8/13。无独立CCD/SNR机会／纯度及完整原训练源竞争认证，不采用、不搜索第二阈值。
- 61968755首次候选QSO读出保留；61968877以全部新增J2015.5位置及原目录共同竞争独立核验，52/60新增QSO与原读出数值一致。两档P68为7.308/8.496，原始零点／区间／覆盖保留，不能把QSO位置匹配当暗星正确率。
- NGC原197双轴偏差、真实K／48同步参考抽样、6,471严格亮Gaia及独立深端CMD完成；QSO平移确认及5,105亮星转移失败，关闭。最新图197全同成员，整体偏差仍在；深端后两档仅37/212与0/203有科研自行。
- 133,980盲QSO、16条件误差模型均未全面通过转移；交付895天空像素／1,151像素×星等统计单元附加证据。原状态／4×4协方差不改，采样较充分不是恒星身份认证。
- F会计5,443,123成员集不变、65,996连续对应；8个同输入r核心实际退出1,218参考支持+1残差、进入6支持+4残差，净−1209／全−1305，剩余未详追因果明确标记。OOM用18签名块恢复，不重做生产。
- 219测试以单线程数值库通过，脚本语法、5图目视、公开聚合及链接审核。真实40,001 QSO／800draw逐值不变；61968365实际复用884核心完整签名分区，尾部派发拆为分区／单节点累计／单节点盲质量。
- 15个作业含失败／OOM／身份复核，实际AllocTRES折算0.04262节点小时（性能0.00175）；最终队列为空。任务PScratch快照2.370GiB、1701文件，不冒充峰值或全用户配额。
- 更新PROJECT_CONTEXT／PLAN／AGENTS、中文报告、质量说明、运行记录、5图和去标识统计；原始／逐源／参考材料留PScratch。公开允许列表和源端SHA核验后推送当前分支。
- 下一步：当前不扩区、不新调DCR／颜色／误差模型。讨论独立暗恒星身份、颜色与观测条件混杂及科学用途，再按真实独立年／夜／季和参考连通登记新批。

## 2026-11-25 · v2.0 科学可用性启动

- 61967856交付冻结目录质量证据附表：11,398,015采样较充分／4,097,781采样受限／130,162非r锚点；不改协方差或冒称恒星认证。14,091,286全星等源位于有QSO证据的位置单元，展示面积不当认证面积。NGC197最新图物理成员全部相同，均值−8.548／−2.939，原图诊断与最新图分列。
- 完成5幅聚合科研图并目视。报告改用真实盲单run−5.0%／约0%；深端光度与自行分母及共享误差分列。219测试以单线程数值库通过；首次本机原生sklearn线程段错误原样记录。

- 61967287以9.0GiB峰值完成18断点汇总：5,443,123原物理成员集完全不变；66,348／66,350变化集有65,996个双向唯一≥60%连续对应，352／354无唯一连续性，旧域5,509,471→5,509,473。不可把成员变化当作新增／消失恒星。
- 61967420完成NGC197旧样本逐值复现、6,471严格亮Gaia、实际物理组K及48同步参考抽样。QSO确认集未过门槛，5,105亮星北偏差−0.616→+1.419，关闭唯一局部QSO平移。新独立CMD在21.5–22、22–22.5、22.5–23的自行恢复分别约79.5%、17.5%、0%；不冒充成员正确率。
- 唯一形态候选仅放宽all-r锚点且要求独立唯一SDSS STAR；其他路径与未知语义不变。留出年在所有目标band进入关联前物理切除。生产末尾拆分参考分区、单节点累计、单节点盲质量，预算上限仍3节点小时，保留旧作业恢复入口。

- 61966448的8个r计数追踪全部完成：主要为更新参考支持后的m3_support退出；18个64核物理成员缓存均保存后，驱动集中返回完整行导致OOM。原输出保留，改为逐块压缩及128位检测哈希分区汇总，不重读已完成拟合。精确成员集变化与恒星出生/消失分开，另检验双向唯一≥60%成员连续性。
- 61966558在读取新深端PM前冻结NGC独立模板。有效目标／评价背景面积0.117891／0.114415平方度；21.5、22、22.5等模板中心g−r为0.48、0.53、0.68。唯一选择候选先登记：0.6≤NSC形态<0.8且唯一SDSS STAR证据；几何QSO潜在池亮53／暗65，未读取候选PM。

- 16核心已完成91,181源的原物理成员与funnel逐值回放、QSO PM零差。21–22几何672／恢复544；22–23几何451／恢复105，形态退出194、无SDSS79及SDSS质量／位置63。519,172个物理r锚点缺失／范围外形态均为0，NaN绕过在该代表范围影响0。原冻结规则保留，最多一个候选另登记。
- 61965915完成133,980盲QSO质量分析。16条件中没有一层同时通过身份验证／确认与八新窗转移门槛；统一经验误差标尺不采用，保留原covariance及实际欠覆盖证据。
- 61966119核实旧域all-band+2、physical-r−1305；192核心有计数变化，按元数据绝对变化选8核心贡献净−1209，继续追踪实际退出。NGC9核心Gaia缓存含既有visibility字段，发布像素mask/nexp/depth均可访问，无需新增Gaia查询。

- 61964815 完成16核心预登记，7,605,114条规范检测。61965574完成真实40,001 QSO／800draw／5方法／4对比逐值等价，原43.10s／3419MiB，分块26.49s／1001MiB；缓存复用0.029s。
- source_funnel及非r路线仅新增可选追踪，不改原判定。全部207项测试通过。61965664因启动目录缺少相对configs而在读取前失败；启动命令修正cd到代码快照，原回执保留。首次部署SHA在上传未完成时正确拒绝，传输完成后才解包并运行。

- 完整读取 GPT Pro 最新8850字审阅及用户提供任务书，从0568500新建 `experiment-a-v2.0-science-usability`。冻结已有生产解，按A–H登记工作包和10节点小时预算。
- 核对实际 source_funnel 的NaN形态语义、盲shape字段来自成功legacy控制、参考公共协方差已传播及汇总单节点瓶颈。原判断保留，候选独立版本。
- 实现bootstrap按draw分块、复用方法中位／P68，保留随机序列及对象顺序；下一步模拟回归和真实较大样本等价／成本核验。
- NERSC认证有效，Slurm无遗留任务；先导61964815按原缓存登记16核心。个人余额与资源审计继续核对。

## 2026-11-25 · 广域拟合完成与汇总超时恢复

- **本批完成。** 61957238 在三小时时限前写出完整科学回执，超时后 61962941 校验复用，仅补齐盲质量；439 秒完成。61963365 在 188 秒完成重放审计，61963820 在 182 秒完成最终身份修复。候补均已取消，末次 `squeue` 为空。以下早先等待／恢复状态为历史记录。
- 已验证新增 597.262 名义／595.694 几何机会平方度、3,763,787 解；累计 2,751.446／2,728.590 平方度、15,625,958 解。当前物理 r 对照 11,982,829，净增 3,643,129。1,152 旧核心重放、1,099 复用。三图精确重复、跨核共享检测和未解决归属均为零。
- 最终盲目录严格共同 QSO 109,293／19,884，两档 P68 为 6.533／7.863 mas/yr，较 Xiao 降低 14.7%／24.3%。已知位置控制 105,682／47,095 单列；新批单 run 21–22 等仍比 Xiao 差 2.7%。累计盲北向零点 −0.980／−0.581，误差欠覆盖保留。
- `production_replay_readout.py` 修复观测机会的光谱身份浮点精确连接。真实 CSV 重写漏计 2,759 身份，数值容差唯一连接后 32,428 全部对应，最大差 3.76e−7 mas；目录、精度样本及重放成员逐值不变。诊断实现 SHA、原输出和修复输出独立保存，无新拟合或校准。
- 更新 `PROJECT_CONTEXT.md`、`PLAN.md`、`docs/running_v19.md`、中文报告、汇总图及聚合；新增 `wide_completion_figure.py`、恢复脚本与身份连接回归。Slurm 资源折算合计 33.106 节点小时（含失败、超时；非项目最终账务审计）。204 测试、脚本语法、图件目视、聚合字段及 SHA 检查通过。
- 未决项：局部零点、误差覆盖、暗恒星身份认证及不同观测条件的适用范围。保留 NGC 5466 系统差、沿扫描项负结果。当前不新开天区计算；后续按冻结 C0/W0、资源与真实支持登记下一批。

- 61957238 完成第二分区 91 条归属差异核验、归属后目录和 14 个窗口几何支持。累计索引已保存，全区统计仍在计算。运行中延时申请被 Slurm 拒绝。单节点 61962437 等待当前作业退出后接续，普通候补和最终质量依赖已更新。
- 新增逐统计样本签名缓存与并行预计算入口，复用原统计函数、800 次对象抽样及原观测组敏感度。当前冻结作业未被修改。利用空闲分配对真实 25／25 已知位置及盲 QSO 比较，串行、并行和缓存结果 SHA256 逐值一致；缓存改写及输入范围变化的两项回归测试通过。恢复入口独立记录统计实现 SHA 和冻结科学提交，完整目录回执优先复用。
- 用户要求持续监测到完成。61956488 仍因优先级等待，已申请两节点交互作业 61957238 执行相同科学版本与签名输入。普通恢复作业等待交互作业退出，61956489 依赖任一成功完成。北部 884 核心分区复用通过，第二分区的归属审核和目录、观测条件统计已完成，几何覆盖逐窗核验中。
- 核对 NERSC Slurm 与签名阶段回执。61911163 已完成 624／624 个新核心取数及参考提取，含 halo 标准化检测 416,054,468 条，失败为零，复用 29 份输入和 27 份参考。
- 61913025、61913029 两套共同参考图完成。61913030 完成 1,776 个核心拟合，其中 624 个新增、1,152 个旧区重放。新核心归属审核前 3,763,792 个全波段科研解。此前 1,099 个未受影响核心继续复用。
- 61913031 在归属、几何支持及质量汇总阶段达到 90 分钟时限，最终累计回执尚未闭合。两个参考域的预归属统计均无精确重复及共享检测冲突，J2015.5 归属差异通过原签名 overlay 流程处理。一个参考域的科学分区断点已完成。
- 以同一科学提交和相同输入提交两节点 3 小时续跑 61956488，复用现有拟合、预归属统计及已完成分区。61956489 依赖该阶段完成后执行重放前后及光谱机会读出。保留原超时和已取消依赖回执。
- 下一步核验最终归属、累计面积、严格共同 QSO 及公共汇总。新增源数目前为归属审核前数目。

## 2026-11-24 · 下一批扩区、NGC 5466 和沿扫描试验

- 以 a8938ea 建立 v1.9 分支，核对 GPT Pro 的最新工作包和资源。61910621 在 Slurm 以原生 SDSS 扫描和 NSC CCD 计算几何。首次登记 61910760 的完整旧图重放预测无法组成合预算的 500–1000 平方度整窗组合，保留原快照。扩大几何快照后，61910796 在 47.61 节点小时预计预算内登记 8 窗、624 核心、597.262 名义平方度，包含 1,152 个旧核心的重放预计。61910834 普通队列作为候补，61910861 的四节点首段 16／16 通过，含 halo 标准化检测 10,130,666 条，预算外推仍为 47.61 小时，自动继续整批。61911072 核实八个窗口的训练星系均有真实旧图共享组。 原四节点批量起始吞吐低于历史批次，Slurm 按实际内存重新配置为每节点五路取数。61911163 以原科学提交和目录续跑，取数和星系回执可逐核心复用；原分配与启动失败保留。61911157 排队自动提交最终质量读出。
- 61910657、61910704、61910746 用原 9 核心完成 NGC 5466 的独立位置、CMD、等面积背景、局部光谱 QSO 和 Xiao2025 双向唯一历元对照。初次 north 和原 SDSS ID 对应均为空，随后以 south 和已签名的 J2015.5 传播索引完成。197 个暗端候选有自行，196 个对应 Xiao2025。加入暗端后两轴条件平均方差下降约 13%，空间零点和候选污染限制整体自行。 [科学报告](reports/experiment_A_v1.9_next_production.md)
- 61910639 在两个真实开发窗按静止星系身份做重复 SDSS r 天测差分。线性 FIELD_ID 项的留出位置 P68 改善 1.39% 和 0.05%，均未过 3% 门槛。保留负结果和 C0/W0。 [统计](results/summary/v19_scan_residual_summary.json)
- 61911014 对原 196 同源暗端候选补齐两种目录的报告误差和等权均值。按原表行索引读 DESI 项，逐值核对发布自行和原位置索引。首次探针修复 FITS 切片后的字符串型别差异；原选样及此前统计逐值一致。Xiao2025 均值较接近亮端独立整体自行。
- 61911015 以原签名盲读出验证重放前后对照入口。两档严格共同数 82,714／15,339 和 P68 比率复现。已保存 r 形态值未知的源与低于 0.8 的源分别汇总，后续用实际完成的分片评价。61911117 在已签名旧窗两档验证逐光谱坐标的真实覆盖，2,213／2,217 与 953／955 个几何及时基机会。新增相同科学口径的读出依赖。
- 新增取数、参考计划、拟合及归属派发入口。大型输入、签名、成员及回执留在 PScratch。 [生产记录](docs/running_v19.md)

## 2026-11-24 · 冻结目录质量与受限预算优化

- 按组会后的任务书恢复研究，以 2e4a04a 固定科学结果，从 ec099d6 新建 `experiment-a-v1.8-catalogue-quality`。核对 Iris、PScratch、Slurm 历史与当前调度。较慢的普通 shared 排队改用 debug 和共享交互小分配。 [资源与预算](docs/resource_plan_v18.md)
- 61909983 在三个参考域以相同输入回放六核心、2,644,400 个检测和 30,589 个科研解。原版 1baee96、优化版 d33148d 的五件逐核产物均与签名原件逐值一致。含输入核验的每核心耗时合计下降 15.0%，稳健拟合用时下降 56.2%，单 worker 峰值 +0.6%。本地 `PYTHONPATH=src python3 -m pytest -q` 在原单线程数值库设置下通过 201 项。 [性能回执](results/summary/v17_catalogue_performance_summary.json)
- 61910115 完成 2,251 核心光谱与最终归属读出。两档 82,714／15,339 个严格共同盲 QSO，相对 Xiao2025 的 P68 改善 17.8%／28.2%，相对 NSC DR2 改善 58.5%／54.2%。多 run 的误差欠覆盖在去除组中位后仍存在。绘图复核与统计同步至公开报告。 [盲目录回执](results/summary/v17_blind_catalogue_quality_summary.json)
- 61910110 在四窗 16 核心重放 932 个 QSO。653 个原盲/已知共同 QSO 中，639 个的物理检测集合相同。早期 SDSS 留出星系残差传播在 21–22 等四窗未降低北向绝对零点。保留 C0/W0 及这项负结果。 [偏差试验](results/summary/v17_catalogue_bias_probe_summary.json)
- 保留早期试跑失败回执。基准探针需兼容旧版入口，Slurm 快照用真实 Git 历史绑定签名。偏差探针改用实际 ICRS 模块和档案本地分母字段。老分片缺少 DESI target ID，统一使用冻结去重光谱表的发布坐标及来源身份复现匹配。后续优先针对同星系重复观测检验扫描内的空间残差，并预留 NGC 5466 的小预算科学演示。

## 2026-11-22 · 组会 QSO 改善率图修订

- 核对后发现旧图的左右列标题与参考方法的数组顺序相反。按方法名称绑定参考 P68、图题和色标，以 1−P68(全波段)／P68(参考) 着色。分别采用 Xiao2025 的 −40% 至 +60% 和 NSC DR2 的 −30% 至 +90%，正改善越大红色越深。
- 用冻结公开汇总执行 `meeting_figures --set gain`，核验两档真实 HEALPix 像素的参考方法和超界计数，复核全天及局部 PDF 版面。替换两组 PDF／PNG 并更新图注及文件校验和。 [更新后的图注](reports/meeting_2e4a04a_figures.md)

## 2026-11-22 · 冻结结果的组会图件

- 用户暂停扩区和方法研究。按 2e4a04a 只读冻结星表、物理成员及光谱池。用 NERSC 61736396 用真实 ICRS 坐标重算 NSIDE32／64 的 QSO 分箱，四路 P68 与 79,938／35,416 样本逐值复现，显示门槛独立记账。
- 61736545 核验全部 2,251 核心和 11,862,169 份归属记录；61737669 的 11,803,999 个官方 NSC 唯一成员对应和 61738105 的六张原轨迹由已保存结果生成。首次分片恢复了 Python 3.8 字符串兼容性，汇总结构零及案例配置以实际存档修复，失败日志保留。
- Xiao 旧编号没有直接交集。61737971 核实归档 MJD_DESI 为十进制年份，与 SDSS 时刻及联合时基一致；61738579 将归档位置传播至 J2015.5，得到 5,196,887 个双向唯一位置对应，保存缺失、歧义和宽窗尾部。已保存的逐源自行保持原值。
- 汇总实际支持面积、覆盖、零点、误差分布及原消融。使用 PDF 渲染和 PNG 预览核对版面，单线程测试 200 项，继续等待组会决定后续路线。 [组会图注](reports/meeting_2e4a04a_figures.md)

## 2026-11-21 · 804 平方度批次及 2,154 平方度累计目录闭合

- 八节点 61688875 完成西部 1,099 核心，和 61688874 合计 2,251 个核心均通过状态、协方差、参考及检测签名核验。61689003 完成西部归属和足迹，61731451 合并三图，61689055 导出去标识汇总。候补合并作业在确认公共回执后取消。
- 新批 804.097 平方度、794.344 平方度具参考及时基机会、4,279,522 个全波段解，净增 1,283,269。累计 2,154.184／2,132.865 平方度、11,862,169 个全波段解，净增 3,016,353。合计 41,361 个无重叠物理组、11,852 个输出像素。所有未解决归属及跨核心重复计数均为零。
- 累计两档 79,938／35,416 严格同源 QSO 的二维 P68 较 Xiao2025 降低 19.5%／25.3%。短 NSC 时基、北天单 run 和追加 r 锚点北向偏差均保留。更新根目录、中文结果报告和三图，校验结果及公开文件清单。默认本地原生 DBSCAN 并行环境复现段错误，按既有单线程设置运行 200 项测试通过。科研版本继续冻结，下一批按实际共同覆盖和参考连接登记。 [科学报告](reports/experiment_A_v1.7_2154.md)

## 2026-11-21 · 西部共同参考闭合

- 61710358 到达四小时时限，保存稳健拟合和 39 次同步星系抽样。61718833 复用 1099 份重投影和这些断点，补齐余下 9 次抽样并完成参考回执。候补 61708156 在核验参考回执后取消。
- 西图保留 20,760 个物理观测组，单一参考分量。1,274,137 个留出星系的跨巡天中位位置差由 +0.84／−25.83 mas 降至 −0.32／−1.03 mas。求解主进程峰值 141.1 GiB；原冻结模型保持逐值验证的实现。
- 西部八节点拟合 61688875 已满足参考依赖，覆盖 468 个新核心与 631 个需重放的旧核心。依序等待拟合、61689003 西部科学、61689004 三图合并和 61689055 汇总导出。

## 2026-11-21 · 西部参考断点续跑

- 整节点续跑等待普通队列且无开始时间。增加由冻结输入回执及版本绑定的可选断点，保存稳健权重和已完成的逐次同步参考抽样，以便短分配之间接续。
- 检验部分抽样缺失时只重算相应抽样，零点和全套抽样逐值相等。校验和异常会中止对应恢复。相关 17 项及全套 200 项测试通过。b97f8f3 已通过 Git bundle 签名核验并部署。61710358 在一整节点开始可恢复的真实求解，61708156 等待前一分配退出，西部拟合依赖其中一个有效参考结果。

## 2026-11-21 · 西部共同参考的内存恢复

- 61688769 用冻结 C0 在西图求解，4 小时 4 分时超过 445 GiB 内存限制。保留原日志和 1099 个已签名重投影分片。瓶颈是大范围共同组求解时原始 halo 表与拟合数组同时驻留。
- 求解只保留训练矩阵、连接表和留出统计所需列。分片审核通过有界缓存核对原回执并重读，抽样只保留物理组参数。保持输入检测、归并、组选择、权重、随机种子和 48 次同步抽样。
- 与原版逐值比较了零点、全部抽样、物理组支持、留出汇总及诊断输出。补齐原测试的输入签名后，相关 16 项和全部 199 项测试通过。重跑的验收依据仍是完整西图、已登记分片和三图保留组交集。 61708156 已按整节点内存和三路抽样提交，复用 1099 个重投影，已把 61688875 重接至续跑作业。原失败目录和日志独立保存。

## 2026-11-21 · 北东新窗归属与独立光谱读出

- 61688874 在 1 小时 50 分内闭合两图 1152 份拟合回执。61689000 完成两图归属、实际足迹和分段科学质量。61706960 从同一签名光谱池读出四个新窗的严格共同 QSO 和盲源验证。 [阶段质量读出](results/summary/v17_future_north_east_new_readout_summary.json)
- 北东四窗 356.546 名义平方度，355.925 平方度有共同参考及合格观测时基，1,513,709 全波段解，物理 r 对照 1,262,137，净增 251,572。21–22／22–23 等共同 QSO 9,121／3,859 个，相对 Xiao2025 改善 4.6%／9.8%。21–22 等单 run 的 P68 高 5.0%，多 run 则降低 16.8%。
- 西部共同图继续求解，完整三图参考、归属和累计口径待闭合，当前累计公开基准保持 1350.087 平方度。

## 2026-11-21 · 两图闭合及整批生产接续

- 61666919／61673629 完成北、东共同参考，分别保留 5,552／15,049 个物理观测组。两分配的剩余资源完成西部 1099 核心重投影、北部两核心真实先导与 133 个新核心的签名预拟合。预拟合有 476,784 个全波段解，最终归属和独立质量审核待整批回执。 [实测回执](results/summary/v17_future_partial_reference_and_fits_summary.json)
- 原授权账户的 CPU 余量恢复，大规模调度验证通过。61688874 八节点拟合北东 1152 核心，使用原 W0、J2015.5 和冻结成员选择，保留北部已完成的签名拟合。61688769 排队求解西部参考，后续拟合和分区科学作业用签名依赖接续。
- 最终合并 61689004 核验全部 2251 核心和三图保留物理组，然后执行光谱配对、区域归属和公开质量图所需的读出。等待整批有效面积和实际解数。

## 2026-11-21 · 804 平方度取数与参考提取闭合

- 四节点 61627813 在 2 小时 54 分钟完成 852/852 核心，各取数及参考提取签名通过，累计 419,424,538 条标准化检测（含各块 halo）。估算参考图范围使用实际星系训练组，不改变已登记天区和选择。 [取数完成](results/summary/v17_future_intake_verified_summary.json) · [共享观测组](results/summary/v17_future_shared_physical_groups_summary.json)
- 61653240 等待共享节点资源，用一节点 61666716 完成签名账本与实际组交集。三图分别含 468 新＋631 旧、288 新＋336 旧及 96 新＋432 旧，五套旧图均有物理组受影响。预备星系行数分别为 144,698,200、32,360,230、83,438,741，含 halo。 [实际参考图范围](results/summary/v17_future_reference_plan_summary.json)
- 六节点完整拟合的 `sbatch --test-only` 被个人 CPU 额度限制拒绝。参考输入较少的北图可在单节点额度内推进，61666919 启动原 C0 联合求解。按当前实际编组，单用 951 核心批次拟合耗时外推至 2251 核心约需 33 个节点小时，参考求解与质量读出另计。

## 2026-11-20 · 1350 平方度科研目录交付及下一批启动

- 原归属作业在普通队列等待。以两节点 61642603 完成归属、14 窗足迹及严格同源汇总，三个无交集的原分区复用。更新的两图重新归属 52 个全波段解和 34 个 r 解，外边界归档 2 个全波段解。最终跨核心共享检测、精确重复坐标及未决归属均为零。
- 新 302.415 名义平方度实得 297.364 平方度参考及时基几何机会，1,514,096 个全波段科研解，净增 315,509。累计 1350.087 名义平方度、1338.550 平方度参考及时基几何机会，7,585,222 个全波段科研解。新范围在 13,077／6,244 个共同光谱 QSO 上的 P68 相对 Xiao2025 改善 24.0%／28.8%。按实测层级保留偏差和条件覆盖。 [科学报告](reports/experiment_A_v1.7_continuation.md)
- 61627753 按质量回执登记下一批真实 10 窗、804.097 名义平方度。61627813 四节点启动 852 核心取数，十个真实先导全部通过（3,270,368 条标准化检测，含 halo），在空闲份额完成上一批的八项聚合导出。公开文件通过逐项 SHA 核验和源级字段检查，两张科学图通过目视检查。 [聚合校验](results/summary/v17_continuation_publication_summary.json) · [选区回执](results/summary/v17_future_registration_summary.json)

## 2026-11-20 · 冻结拟合闭合

- 六节点作业 61627443 用 2 小时 20 分钟核验全部 951 个受影响核心，复用另 448 个签名核心。已闭合 1399 个核心的拟合账本，未出现分片失败。新 304 个核心在最终归属审核前有 1,514,096 个全波段科研解。 [拟合回执](results/summary/v17_continuation_fit_summary.json)
- 归属、实际站点足迹和科学质量作业 61627488 已解除依赖。继续核验跨核心共同检测和 J2015.5 位置，实际有效面积及同源精度以科学读出为准。

## 2026-11-20 · 共同参考闭合

- 61630485 在 2 小时 42 分钟内完成参考及留出核验。西图保留 15,058 组，东图保留 12,580 组，复用三图后共有 32,443 个保留物理组。五图两两交集为零。早期候补 61627396 因成功依赖已取消。 [共同参考回执](results/summary/v17_continuation_reference_summary.json)
- 西部 642,542 组留出星系的跨巡天位置中位差由东／北 −3.53／−23.19 mas 变为 −0.55／−0.71 mas，二维位置 P68 从 169.26 降至 163.10 mas。留出位置评估和最终 QSO 自行零点分别保留。
- 61627443 已解除依赖，等待六节点拟合分配。按签名复用东部先导、三套无物理组交集的原图及其 448 个拟合核心。全批科学面积待拟合和归属读取闭合。

## 2026-11-20 · 东部共同参考与真实拟合先导

- 61630485.3 完成东部参考求解及留出统计。新图覆盖 160 个新增核心、272 个旧核心，保留 12,580 个物理观测组。586,338 组留出星系的跨巡天位置中位差由东／北 −6.26／−15.64 mas 降至 +0.17／−1.00 mas。西图继续求解。
- 利用同一分配中已空出的东部节点，61630485.5 跑通两个真实拟合核心。11,785 个全 NSC 科研解和 7,569 个 r 对照解通过拟合回执核验。全波段状态、4×4 条件协方差、J2015.5 边界及重复检测检查通过。正式归属统计仍需全批回执。 [先导回执](results/summary/v17_continuation_east_pilot_summary.json)
- 较大批次取数入口接入原签名回执闭合逻辑。新取数、已完成缓存及不同几何拒绝三条路径通过小测试。调度中首个分配继续等待当前批次的归属验证。

## 2026-11-20 · 302.415 平方度输入闭合

- 61625135 原取数及参考步骤完成 297 核心，七个初始 Data Lab 查询失败留档。61627725 已单独补齐其中两个。61630264 在两节点核验并复用 299 核心，补齐其余五个。304 核心全部通过输入及参考签名，含各自 halo 的标准化检测共 285,016,145 条。
- 使用实测训练组的交集锁定仅东西赤道两图重算。61630485 在两高内存节点用原 C0/W0 和原切平面中心求解。两域为 144 新＋375 旧、160 新＋272 旧，三个无交集的原参考图及 448 个拟合核心复用。
- 两图分别完成 519、432 个参考分片的共同投影。若首个参考分配失败，61627396 按 Slurm 失败依赖接续并复用有效回执。拟合等待任一参考作业成功。
- 修正归属流程的预汇总退出处理。预汇总发现跨核心归属时会先记录科学统计及光谱池，再返回失败。续跑仅在两份产物的参考图及拟合 SHA 一致、无重复检测或重复位置时接入正式归属审核。五种出口和签名组合通过小测试。科学导出同时从最终归属回执汇总三类源的实际夜／季、时间杠杆、波段支持和形式误差。
- 复用首批取数分配的少量资源完成后续原生几何预查。从旧排序读取和重建时统一排除已处理窗口。保留最初预查和 Data Lab 查询失败日志。有效候选为 10 窗、804.097 名义平方度，参考前几何机会 799.563 平方度。61627753 等待 302.415 平方度完成归属核验。较大取数申请超过当时个人可用节点小时，保留原账户并改为首个四节点、四小时可续跑分配 61627813。

## 2026-11-20 · 生产接续与签名成员审核

- NERSC 认证恢复，原作业 61625135 持续执行。核实有 Data Lab HTTP 400 的分片使用原查询和缓存续取。61627356 依赖原作业退出，仅补跑缺少完成回执的取数／参考步骤，再验证全部 304 核心和训练物理组。
- 排队 61627396 共同参考、61627443 冻结拟合、61627488 归属及科学汇总。根据新旧实际训练组定受影响参考域，其他区域复用原图、源解及科学回执。61627506 预查下一批原生几何，正式登记待当前批次通过核验。
- 61627266 直接读取冻结成员，复现全 v1.7 P68。新范围排除 w320_090 后，两档合并 P68 为 6.714 和 9.292 mas/yr。以 16,309 个留出星系完成 A 区跨巡天位置检验，复查五参考图的追加 r 锚点零点。只有去标识统计同步，公开 SHA 与 ebe0cf1 的签名生产回执一致。
- 续跑读出按已存在的源级观测标志统计实际源数和核心面积。源状态、误差和选择规则仍从签名目录读取，质量标签不参与拟合。

## 2026-11-20 · 广域续跑与专项审核

- 核对 GPT Pro 的完整建议、`ebe0cf1` 的仓库记录及公开 SHA。下一阶段维持冻结 C0/W0，优先关闭 61625135 的 304 核心输入，再按真实组连通统一参考。
- 对公开聚合运行分层核验，增加专项审核、窗口对照图和汇总。w320_090 影响净增密度，排除该窗口仍有显著产出增量。恢复 A 区、追加 r 锚点北向偏差和正式资格的分母已分别记录。
- 续跑检查时 NERSC SSH 返回认证拒绝。最后核实的远端状态为五个取数和参考先导完成。实际后续输入回执、逐对象 P68、独立留出星系及更新后的共同参考在认证恢复后核对。

## 2026-11-20 · v1.7 广域批次结算

- 61622268 在已完成西图归属核验后，从原数据及 COUNT 锁定的 CCD 查询缓存接续西赤道缺失面积回执。保留 61619719 的间歇 Data Lab 元数据失败；西图未重跑拟合。
- 61622614 闭合两组合计 1095 核心的拟合账本，重用五图校验完成的参考、归属和足迹。标准 ICRS 输出共 6,071,123 行，NSIDE=128 私有索引按 J2015.5 最终归属。累计 1047.672 名义平方度、1041.187 平方度有共同参考及合格时基。
- 新 748 核心与既有 347 核心分别统计。两档同源 QSO 全区 P68 相对 Xiao2025 由 8.298／12.463 降至 6.656／9.177 mas/yr。维持全波段 C0/W0 的科研生产，按实际 run、时基、参考及成员分层读取。正式空间零点和公共误差继续待认证。
- 61625135 从签名科学结果导出去标识统计并核验聚合 SHA、归属和小分母。运行 `PYTHONPATH=src python -m deep_pm.nsc_wide_figures` 生成并检查覆盖和观测条件图。更新科学报告，199 项本地测试通过。
- 61620149 原生几何登记 302.415 名义平方度、304 核心。61625135 在科学结果核验后开始下一批实测取数，五个先导有 2,673,974 条标准化检测，含各块 halo。继续逐分片取数、共享物理组核对和共同参考。新增批次面积在目录完成后结算。

## 2026-11-20 · v1.7 公开汇总粒度核验

- 复核广域发布的观测组汇总代码，发现首批公开的两份缓存区统计有部分分组低于原定五对象阈值，数值可退化为单个 QSO 的自行。收敛缓存区大汇总的 144 项、新缓存区光谱汇总的 42 项观测组统计为计数。原科学汇总和回执仍在 PScratch，满足分母阈值的科学数值保持。
- `known_cohorts` 在公开聚合时实施同一最小分母。完成语法检查、汇总递归核验及 199 项测试。广域末次导出提前安排在汇总作业之后，并绑定原 SHA 和公开 SHA。

## 2026-11-20 · v1.7 广域取数

- 61578000 在首批核验通过后等待 regular 优先级。分配到两个各四节点的 Slurm 任务 61581878、61581879，按互斥核心子集取数。每个子集用原提交、固定配置和同一个分片签名缓存。小范围尾段可并行续取，逐核心签名锁保证同缓存重放。61578000 在两个提交结束后核验并接续余项。
- 核对广域合并入口，将新归属工具的源码快照与冻结拟合／参考的运行版本分开。原启动器留副本，实际目录与拟合回执提交须一致。数值拟合及物理判据保持 C0/W0。
- 定点检查四个真实核心的取数、参考输入签名和几何哈希。正常续跑将已核验分片直接记作缓存命中，四个复核均无需重新取数。拟合调度为每节点 184 GiB 的步骤总申请量预留上限，源码与数值选取继续冻结。
- 核心 `w170_080_06_10` 在原区间取得 Data Lab HTTP 400，原查询复探返回 200。两个原始失败进程保留，同源码、同配置的后续续取和星系参考回执已通过。
- 两个四节点取数初始分配达到 4 小时时限，已有 734/748 个不同的核心参考回执，其余集中于西赤道图。61596120 用原签名重放并继续，61596119 可并行求解输入齐全的物理图。所有图完成后再按总回执核验参考组交集。
- 61596120 关闭 748/748 核心取数与参考提取，736 个从已签名缓存逐项重放，12 个完成续取，最终失败数为零。
- 61596119 西赤道准备因冻结 v1.2 参考摘要缺少投影中心字段退出。核对原 `eab6a2b` 固定 (350°, 0°) 投影，缺字段时从既有 v1.2 规则恢复，并逐条核对已存切平面坐标至 0.0001 mas。保留原失败回执，修复仅重放西赤道。投影与参考针对性测试 12 项通过。
- 61596119 四图成功，在 12,043 个保留物理组上任意两图无交集。先导三核心数值、ICRS 和协方差通过。从 61604618 继续这些图的冻结拟合，待西赤道全图冲突检查。
- 西赤道修复测试 61598806 因 Slurm 嵌套 CPU 绑定退出。61599729 在单节点验过 375 核心引用与历史投影，求解触及 192 GiB 分配上限。按实查节点内存，61606877 给相同数据、种子、同步抽样和数值模型申请 445 GiB；保留绑定和内存失败回执。
- 61606877 完成西赤道 11,579 组。61614649 复核五图共 23,622 组，十对图均无共享保留物理组。原失败尝试和旧冻结图继续独立保存。拟合按西赤道 375 核心与其他四图 720 核心分开并行。
- 61604618／61614733 完成 720／375 核心数值核验，归属前合计 6,071,129 全波段解，无拟合失败。61616143 完成东部与北部新 464 核心，新增 438.256 名义平方度、434.526 平方度共同参考几何机会、2,616,774 全波段科研解。16.6% 源数增量与同源表已同步，西赤道质量由 61619719 继续。

## 2026-11-20 · v1.7 缓存批次结算

- Slurm 61577989 完成 256/256 核心，61580886 完成签名归属和几何／质量核验。61577999 的数值汇总先通过，归属 CLI 缺少已实现的选项导致退出，`3e14adf` 补齐后用签名汇总续行。8 条全波段、7 条物理 r 拟合重新归属。边缘 2 条全波段和 1 条 r 的拟合位置落在登记区外，保留原始文件并从区域出数排除。无跨核心重复坐标或物理检测冲突。
- 184 新核心为 168.243 名义平方度、155.207 平方度共同参考后的几何机会。812481 全波段、638163 物理 r，净增 174318（27.3%）。含冻结 C、联合重放北二区共 326.836 名义平方度、1477556 科研解。A 区 12 个缺乏参考支持的空核心保留。
- 交付中文报告、空间质量图、光谱严格同源汇总及共同参考回执。以 `PYTHONPATH=src python -m deep_pm.nsc_wide_figures` 生成并目视检查图。公开汇总通过递归字段、明确路径、行数和 SHA 核验。冻结线程参数下全套 197 项测试通过。
- 按已经登记的 748 广域核心继续，取数、共同参考、拟合和质量作业依赖顺序保持。暗端 Gaia 不进入验收，当前科研输出保留观测条件和认证状态。

## 2026-11-19 · v1.7

- 新天区南／赤道／北三个真实取数与参考分片回执均通过。分别取得 1,895,357／2,556,179／289,635 条标准化检测，提取 190,169／423,490／48,667 条原 C0 规则参考测量。南区 Gaia 位置查询 HTTP 400 和上个分配释放均保留原日志，在原缓存续验后通过。
- 61576317 原阶段 175 个直接成功和 9 次临时取数失败，分别经原分块缓存、签名补集和 61578654 定向续验完成输入。继续用 61577989 合并所有拟合回执，北二区在同参考图下重放。
- 61576379 实际完成赤道和北部两个共同 C0，保留 2870／2766 组，各一个参考分量。两图彼此及与冻结 C 的接受组交集为零。北一、北二、北三真实先导的 ICRS 状态、协方差、成员唯一性和组身份通过。A 先导零支持/零解保留，B 先导产出 8541 科研解。常规队列 61577019 未起跑时取消，四节点 61577989 接手实际拟合。
- 广域真实几何组预查识别新旧共享组。按冻结 C0 方法规划五套物理图，取数→参考→拟合→归属与质量任务按完整性依赖排队。早期并行的个别图组与 metadata 步骤停止后保留日志；原始科学文件从不覆盖。调低预查空间范围只减少不用的远场 SDSS 计算，原生边界和面积判据保持。
- 原北二区实测重放 3,223 个全 NSC 解和 3,013 个 r 控制，四类科学文件逐值相同。直接取数与已签名 r 缓存补集在 A、B 和北三各一真实核心的所有检测、误差、标志和官方结果逐值一致至读取精度。Data Lab 短时 HTTP 400 重试返回成功，原日志与失败回执保留。
- Slurm 61576379 用 SDSS 原生扫描和实际 NSC CCD 时基登记 187 父片、720.836 新名义平方度，南天／赤道／北天 131.380／342.178／247.278。参考前几何机会 718.167，待实际 C0、拟合及归属核实。61577019 按共同图完成后依赖排队。

- 阅读 GPT Pro 最新建议并以用户确认的冻结方法切换广域科研生产。从 `992c9f1` 建立广域分支，检查 PScratch 缓存和实测输入回执。61576317 核对后启动 184 核心，61576379 启动共同参考框架。
- 旧图实际有 A/B 1 个、北一／北三 131 个、北一／北二 8 个、北三／北二 3 个共享支持组。按真实组合并参考，保留原星系身份和同步抽样。北二区若需替换参考，在新版本重放实际成员，旧 58.720 平方度不重复计数。
- 为没有 r 测量缓存的后续天区，开放现有新场取数的全 NSC 对象选项。计数核验、SDSS 去重、参考拟合与 W0 调用保持同一路线，避免先重复下载 r 选对象。编译和全套 197 项测试已通过，真实新场待验证。
- 下一批的 SDSS 原生扫描／NSC CCD 机会预查在 Slurm 启动，只读取几何、年份和仪器元数据。当前交付面积仍为冻结 C 加北二区的 158.593 平方度。

## 2026-11-19 · v1.6

- 61575494 重放归属回执以补齐源码版本与条数文案，生成的签名目录通过。首次外层重放比较误要求新回执字节不变，保留失败。61575545 对科学统计和共同字段逐值比较、读回三个受影响核心的全波段与 r 行，位置归属及唯一性通过。
- 完成 v1.6 科学交付。北二区四节点 61574735 取数和拟合 72/72 核心，183204 全波段、147206 物理 r，净增 35998；共同零点／输入／拟合绑定原参考。实际合格几何机会 51.647→57.843 平方度，保留认证范围未知。更新根记录、中文报告与四张公开图。
- 61574986 同星系成对差分完成，DECam i/i、z/z 为正，g/i、g/r、Y/Y 为负，独立边际方差亦未分辨，停止通用夜协方差路线。匹配 C 的 21–22 北向差区间跨零，22–23 的 54 对仍为 −3.27 mas/yr。在相同追加对象上，r 子集已有总体北偏。旧控制 272 条全部重放，271 条止于最终拟合质量，1 条有解但成员恢复不足。
- C 的长基线多 run 21–22 两轴 1σ 覆盖约 50%／55%，短基线多 run 约 73%／71%。北二区多 run 未复制 C 的整体欠覆盖。实测难以确定单一误差机制，保持 W0。独立年 61574788 的五个区域实际完成。61575102 的全历元非 r 精确身份复核分别核对北二区 29 和 C 39 个暗端源，10 和 21 个重现同一物理检测。
- 61575102 全区检查定位 2 个全波段、2 个 r 原始目录归属需移动，保留失败回执。61575187 仅改变逻辑归属，保持完整 4×4、成员和所有合并 QSO 指标。北二区相对 Xiao 两档总体改善 7.7%／12.8%，但 21–22 单 run 仍差 5.5%。非 r 新源空间零点及身份待资格验证，保留科研解，暂缓正式全覆盖。
- 验证用 `python -m py_compile`、线程限额下 `PYTHONPATH=src python -m pytest -q`（197 项）、公开递归聚合字段与路径检查及图形目视检查。全部原始、成员、私人参考与失败回执留在 NERSC PScratch。

- Slurm 61574709 校验 91 核心、481945 全波段和 384234 原 r 控制，三类冻结光谱 QSO 的中位数、P68、NMAD 和覆盖逐值一致。272 个原 r 控制未获物理成员身份认领，其中 271 个与任意全波段输出无成员交集，一个在同核心有部分成员交集。没有重复的旧身份认领。退出追踪继续验证底层原因。
- 北二区沿已登记区域 58.720041 平方度及共同参考回执，1346 组、一个物理图分量。普通队列 61574513 和冗余审计 61574652 等待资源，改用已取得的交互分配后取消待运行旧作业。61574735 的四个先导通过。61574788 单独运行四个先导与 C 重复区整年留出。
- 61574764 的全部七组季节消融通过。重复 C 最暗 181 QSO 的 A/S/B/C 为 5.588/5.607/5.542/5.003 mas/yr，B 最暗 24 QSO 为 11.025/11.281/12.008/11.839。B 原 r 既有 211/77 暗星的年度位置 P68 加新季改善 14.8%/15.8%。原零点作业在列表不能接受 NumPy 数组索引时失败，已修正后待续跑。保留日志和失败回执。
- 初步同夜与跨夜星系各自样本测得多数组 W0 标准化 NMAD 约 0.5–0.7，但样本组成不同。新增同一星系配对与同夜侧重采样，进一步判定是否可识别同夜公共项。单夜与星系数分母保留。新增时序回归测试，197 项套件通过。

- 从干净且同步的 71e41f8 建立 v1.6 分支，核对研究文档与全波段、参考、传播及 QSO 源码。NERSC BatchMode 有效。固定北二区 72 核心整窗，沿 v1.3 几何登记及共同 C0 回执。61574513 四节点先用四核心验证全 NSC 取数与科学输出。历史 r-only 已解封，本轮评估属于独立天区的新方法迁移。
- 新增冻结目录回执和旧控制物理成员审计，检测协方差、归属和冻结光谱汇总能否复现。扩区汇总接收明确共同参考路径，历史 C 重放默认保持。

## 2026-11-19

- 最终方法审计再次核对detection_arrays原生east/north+50mas直接作切平面两轴权重：这是冻结的投影／对角近似，并未补齐原生二维WCS相关项。将该条件写入方法状态、目录协方差说明及中文报告；输出ICRS完整Jacobian不等于已认证总误差。本轮未改权重／拟合／统计，不在读完结果后换基准。

- v1.5公开交付整理：新增nsc_continuous_figures及250KB source-hashed nsc_public_overview审阅入口，保留14MB完整聚合统计；四张新真实统计图已逐张目视检查，无示意曲线。根文档／八步PLAN／AGENTS／中文报告明确单run与原地理普通区两个定义、科研解非认证星数、DCR与误差负结果及正式生产暂缓。公开JSON通过check_aggregate，输入SHA／481945总数／归属／读取API一致；源码py_compile、196项测试及文档片段parse均通过。下一步固定观测条件的公共误差与新增源零点／身份，不增加全巡天或论文工作。

- 61571700原geographic_sets同源读出完成，全区N及五方法P68逐值复现。原普通区1001／353 QSO，Xiao／r／all=12.099/12.627/11.497及17.119/16.421/14.787；相对Xiao约+5.0%／+13.6%，run重权95%为−3.8至+15.9%／+5.4至+23.3%。原普通21–22瓶颈尚不能认为可靠解决，固定已知QSO北向仍−0.977。与单run17.5%／22.1%的定义区别写入根文档、AGENTS、计划及中文报告；不换样本抹去旧负结果，科研版有价值但正式生产仍不启动。

- 科学口径核验：v1.2普通／过渡／重复是固定Dec地理带，不能与当前按每源单／多SDSS run直接当同一负结果。追加原geographic_sets原样复用的同源读出，仅读当前签名QSO向量，不改拟合／选择；要求全区N和每法P68逐值重现后才报告原地理普通区相对Xiao，防止因改分层而宣称负结果逆转。

- 最后读取接口实测Slurm 61571491完成：9个受影响核心+普通repeat_sparse，owned_records对全NSC和r控制的计数与最终公开统计逐项一致，位置都属于J2015.5 owner；原始逐源未同步。公开读取回执的输入SHA与本地汇总完全相同。复现文档Python片段已parse，196项最终全套通过，所有本轮科研计算作业已结束。

- v1.5科学阶段收束：91核心／99.873124平方度，481945全NSC科研解对384219物理r漏斗，+97726（25.43%）；共同QSO4531／2267，普通单SDSS run 2279／1071的P68较r改善17.5%／22.1%、较Xiao18.7%／29.6%。C追加r锚点QSO北向−0.821／−0.755、非r21–23仅290且光谱0／2、误差覆盖条件差异／272旧r未归入r_existing均保留。结论：主线有价值，冻结科研版；DCR／学习误差不采用，不启动正式全覆盖。更新PROJECT_CONTEXT／PLAN／AGENTS／README、中文报告、目录读取与实际方法；四张新统计图及两张前期证据图实际生成并目视核验。

- 61570774两个C控制解释阶段全返回0：固定18／528 QSO原r/full运动与误差逐值0差；重复控制21–22 A/B/C=3.547/3.582/3.390，22–23=5.588/5.542/5.003，主要收益在原r夜其他band质心；普通13／5颗方向不一，保留不足，非新盲区。逐band包含全部有机会u/Y/VR及其负结果。61571217真实重复C信息优化与慢版除job ID所有科学字段完全相同，11:21→0:59，只是效率改进。196项测试通过；原失败、NaN续跑、公开字段拒绝、owner别名拒绝、快照首import拒绝均保留；数据／代码／Git元数据仍PScratch，无原始／逐源同步。

- 61571012归属续验成功：全5+r2按J2015.5移入唯一实际核心，全481945源保留、所有状态／协方差／成员不变，公共统计和私有overlay均已签名。61570772首次import在并发准备同一快照期间失败，无科学数据写入；ready新目录续成功，后续快照创建需串行／就绪后再调度。C重复核心时间消融发现split/information对每颗QSO反复扫描百万行survey列，改只索引实际成员；2万无关行非连续成员的完整诊断／分组逐值重放通过，不改任何拟合／权重／科学值。原4694慢版实际消融继续保留，优化是运行效率而非科学改进。

- ownership overlay首次61570700拒绝：配置还含未入最终91核心计划的试验／子区别名，不能将全部fields当输出owner。改用已签名fits.json限定实际91个半开核心，保留重复／无owner拒绝，新增候选别名重叠仍唯一实际归属测试。原审计和失败保留，不改原科学数据；续跑仅索引与区域汇总。

- 连续C全区多band收益与B主核心方向不同，增加两处原C普通／重复代表核心的同源夜／逐band解释诊断：直接从已签名当前控制重建成员，PM及完整误差必须逐值重现才运行原ABC/B1和删band入口。目标量化C中各真实band／新夜的增量，不据全区结果挑有利源，不称新盲区、不训练新模型。

- 61569158完整连续汇总实测：481945全band科研解／384219物理r，普通单run QSO两档P68较r改善17.5%／22.1%，不是仅B单核心负结果。质量检查发现5个全band公共历元归属超出原锚点目录；61570439全91核心及r控制追踪确认5+2全部仍在区域内，原因是source_funnel检查NSC锚点中位而最终应按J2015.5。保持原源／协方差／成员不变，用可校验ownership overlay转移输出core，不丢弃跨边界源。新增RA0／半开边界／唯一归属／协方差与成员变化拒绝／排他读取测试；修正后实际汇总待Slurm。

- 61568941最终汇总实际读完91核心后被公开检查拒绝：声明core矩形范围仍用ra/dec键，与逐源字段保护冲突。保留防泄露规则，改成明确的core_bounds_deg／ra_bounds_deg／dec_bounds_deg，并在每core即时检查，防止汇总末端才报错；逐源坐标仍拒绝，新增定向测试。不改源数据／图／协方差；原失败保留、新版本只续汇总。此前192项在线程限额下通过，默认本机sklearn原生并行曾segfault，未修改算法。

- 61568425逐一审计五个NaN续跑核心全部通过：天测／协方差／成员严格相同，诊断有效组数仅机器舍入。汇总首次实际运行遇到v1.2旧QSO记录没有position_deg／逐检测ID／误差的历史schema；保留原档案，仅以唯一精确星等+实际曝光列表做标量输出QA，不用PM配对，歧义／无法ICRS回放单列；新科学比较仍用显式光谱索引和完整ICRS。191项全套已通过。旧Home Git元数据取回遇quota，新的裸库和代码快照已在PScratch建立，Home旧快照只读；无数据移入Home。

- 61567212已完成多核心NaN元数据续跑，但旧字节检查把有效组数集合求和的约4–7e-14末位差异当科学变化；实际c_04_05所有天测／完整协方差／成员／r控制／QSO控制逐项完全相同。保留旧严格字节失败，新增仅允许两个effective-group诊断数组1e-12舍入、其余全部字段严格相等的审计；PM／协方差最小浮点改动和成员变化均拒绝。固定诊断遍历顺序，后续复用已完成文件不重算。连续汇总另列物理r控制及全质量标志，沿v1.3已冻结0.8形态分层解释普通区选择，不用QSO重选门槛。

- 连续61565637的c_07_05等核心完成天测文件后在private_blind_qso序列化失败：光谱reference_r缺测NaN未处理，非拟合／数据失败。修复为保留位置唯一匹配的光谱对象，未知星等写null并单列计数，预定义r分层排除未知而不改实际源选择；新增缺星等端到端回归。原失败回执／天测文件不覆盖，新版本仅重跑失败核心并核对解压后天测内容SHA，其他核心继续。

- 相同原全年训练成员重放完成：B5489→5507、北一1777→1778候选，共同参考SHA相同，相同检测PM差至多约2.1e-8mas/yr；改变NSC成员和缺失身份保留分母，不用PM认同源。取数增加55725／24680不等于新增星数。年度非r锚点只相对训练年，与完整目录三类数量分开。增加原C0同局部参考求解等价性控制（不加DCR参数、不采用独立局部图），大坐标植入测试通过；实际诊断待Slurm。

- 公开方法／重现入口补齐：同Slurm配置从完整取数到固定band、全年隔离、成员／冻结重放和连续汇总；逐源原始数据不用于本地。连续汇总显式数值dtype保护零源核心，逐检测／按源二项近似与共同观测误差区分，不能用137相关测量当137独立源。年度重现／零点图已目视检查，183项此前全套通过，新增物理成员重放与汇总定向测试通过；全C仍在运行，不宣称完成。

- 同一61565637分配内额外16GiB诊断完成真实C几何机会面积：r89.560→all99.816平方度，增加10.256；粗网格89.626／99.818，双SDSS field余量一致。不是每源SNR／提取／身份／空间零点认证面积。新增固定旧全年训练成员重放，按SDSS真实检测及完整成员身份，不以PM相近匹配；故意改PM1000mas/yr仍按同一成员识别、改变成员／缺失对象保留分母的测试通过。新增全年重现／QSO零点证据图并目视核验。

- 61565968完整无r索引B／北一／普通C全年盲关联及成员审计全部完成，无失败。B18颗QSO东向−3.418、北一24颗北向−2.167原值保留，95%区间均跨零且宽，不能认证小零点；成员未见已知竞争但有限样本上限非零。B i真实只有独有一夜，不是预想同r／其他band夜，未按预设伪造对照。新增方法状态审计与SDS基线／NSC-only信息解释；连续61565637最大四核心取数已到约百个核验分块，仍在运行。

- 61562636全部完成且无失败：Y实际B足迹1352曝光逐COUNT取回14154检测，七band均存在，原r索引之外合格支持Y17／i76／z97等测量；A实际Y足迹也回收5条原漏测支持Y，不当作新增星。新增真实CCD与SDSS native scan联合机会面积入口，冻结C0支持、物理曝光去重、两网格与双field余量；合成重叠CCD不冒充两历元／Y跨年增加机会及高赤纬面积测试通过。源数／名义面积／合格几何机会／已认证暗星面积分别报告。

- 连续C普通repeat_sparse完整输入和端到端科研先导均真实返回0，61565637已进入剩余核心，保留原共同C0不变。新增可绑定旧测试年份的全band独立年入口，保证取消r对象索引后不因新曝光机会改变原2017/2018测试年；默认历史元数据选年保持，非法年份拒绝、强制原年训练成员逐值相同集成验证。下一步完整新输入B／北一及C的全年隔离、成员与机会审计，不用全历元拟合残差充当预测。

- 61565637取得4节点、256GiB/节点，冻结C原99.873平方度／91核心及单一C0/W0；普通C真实27分块全部通过，科研拟合仍在跑，先导成功后每节点两路补齐／拟合，最多4服务查询。B先导8690全band科研解与6581r控制已实测，非认证星数；七核心逐band结果保留，i相对r新夜还需看其他band重叠。新增真实公开图、独立误差负结果和逐源汇总／归属／协方差／原r光谱重放入口，比例使用对象或观测组区间，不按核心P68平均。

- 61565171的B先导实际757/757曝光路线检测全收回，462816条NSC，比原增加55725；48967条SDSS r保留，峰值约1.2GiB。误差年度两区完成：B额外r锚点21–22的1757源位置P68 60.43→61.63mas，区间为恶化；北一r既有140源北向1σ覆盖降至0.546，旧学习误差不采用。61565474普通区续验发现v0.9原始光度sdss.csv实际上已缺失；进一步允许此可选诊断文件不存在，仅保留已签名SDSS r位置，缺失显式记录、不造空数据。连续C采用原已保存统一物理组C0图，保持参考身份／协方差，避免把参考变化和band混合；未支持组不强行恢复。

- 61565171两节点先导运行，北一冻结星系误差的年度验证完成；普通C区v0.9原始光度sdss.csv未被历史回执签名而拒绝启动。修复为保留已签名标准化位置、另绑定当前光度SHA，不伪造历史校验；原失败保留。新增连续科研目录入口，明确原r质量控制／物理质量r／全NSC及无r锚点三类、全4协方差和未知夜/空间/身份质量标记。三类实际拟合／不重复占用测量／SDSS r星等／完整协方差合成集成通过；此前178项全套通过。新增同覆盖对象逐band及NSC-only／一次SDSS信息分解，不调QSO系数。真实完整连续拟合尚待先导核验。

- 连续C元数据真实完成：6133038全部object索引标签／reported ndet108815173，旧r索引3599174／91860446，预计测量量增加18.46%，按300bytes/report估计30.4GiB仅作资源规划；不是新增恒星数。冻结91核心／99.873平方度及所有实际band/仪器/年份机会。新增可扩展无r条件join取数，默认旧接口保持，原SDSS r位置和所有run不重新归一化，旧NSC记录与独立曝光小区逐ID／坐标核对；合成完整输入测试通过。新增冻结星系夜误差参数的年度预测与共享夜协方差交叉项，解析同夜50mas消除／异夜不消除测试通过。原C0源码已逐参考居中，局部D0差异不能声称新数值居中收益；DCR独立QSO无一致收益，停止扩展该模型。

- 连续C科研输入预查入口冻结原91核心半开归属／sources／references和原图SHA，先按无r条件object总数及reported ndet估算取数资源，并保存全band真实chip/时间/仪器/原支持机会；不读取新自行结果，不把metadata包围框或reported ndet当实际源数／可用面积。该预查与独立DCR目标验收并行，尚未开始100平方度拟合。

- 61561857真实局部DCR两核心完成，57／43组无SE支持损失，B／北一单标量−28.32／−23.39mas/(mag*tanz)，共同留出星系1748／1620的去源均值P68仅74.586→74.315／84.649→84.035mas，尚未验收QSO。新增独立QSO／冻结盲源／全年位置验证入口，组/k同步draw再合入每源公共颜色扰动，反相关抵消／跨曝光同色误差测试通过，175项完整测试通过。七核心ABC及五小区完整取数汇总已去标识核验；Y标签核心中心未必覆盖Y，另预登记仅按已有Y位置几何选小区、取全部band，不按PM或质量选位置。

- 61561345两个计算节点已完成七核心QSO、三核心年度ABC/B1及五小区全曝光取数，所有子步骤返回0，原r/all点估计和误差重放成功；结果待正式汇总。新增唯一标量DECam-g真实天顶DCR局部控制及PSF颜色误差读取／同步参考扰动；D0/D1同局部参考图，保留原全图C0第三基准，避免把参考图变化算DCR收益。几何与一系数植入恢复、精确物理SDSS颜色ID／误差测试通过，完整174项通过；协议在读取真实DCR结果前冻结，尚无新DCR科学结果。

- v1.5第一版新增固定NSC夜信息入口：A/C要求原运动及误差逐值重放，保持SDSS/r身份；新增B/B1固定元数据分组、原季标签和物理组斜率杠杆，年度保留共同参考协方差。小区完整曝光入口取所有相交CCD和所有曝光，双metadata边界、COUNT/截断/旧检测回收核验，无r对象条件。跨RA0边界相交CCD测试及真实拟合年度集成通过，完整171项测试通过；尚未获得新真实结果，下一步Slurm取数与七核心固定QSO／三核心年度信息分解。

- 从干净且远端同步b23f8ef建立v1.5分支，NERSC BatchMode认证有效；恢复git／WORKLOG／PLAN，阅读当前方法与实际科学源码。按用户决定停止SDSS五band位置D，仅每物理run的r；NSC全合格band，ABC区分新夜与同夜，保留共同图和原偏差群。冻结旧PLAN，建立新的八步骤；约100平方度明确是已授权科研试运行，与正式采用验收分开。尚无新科学结果，下一步固定ABC重放和完整小区exposure/CCD补齐。

- v1.4本轮科学决定：多band有固定暗星年度位置和辅助区QSO收益，但冻结新增源绝对零点、误差及非r完整机会未通过；不采用新multi／误差／颜色／A支持解，不触发完整约100平方度multi或全覆盖。更新PROJECT_CONTEXT、八步PLAN、AGENTS、中文报告、实际方法审计和汇总证据图，图已目视核验。169项测试通过；公共JSON逐文件去标识检查，所有原失败回执保留。下一研究聚焦真实DCR／颜色迁移、SDSS共享误差及曝光非r取数，不用QSO调系数。

- 61558069冻结盲源色项零点实测完成、无失败：北一追加r锚点21–22的24颗QSO，P68 7.230→7.149，北向−2.167→−2.189；北三5颗P68 6.354→6.483、北向+2.056→+2.105，仍不能认证新增暗星。61557949同源A配对21–22共同68的r/all=5.846/5.933，最暗共同40为10.153/9.564，不再比较不同成功样本。SDSS质心/发布r误差中位比0.9998–1.0002，场级误差另列；官网误差定义交叉核对，不双计。Slurm色项主求解4分13秒、实测峰值约17.0GiB；原61557533两年度接口失败保留，61557949／61558069已成功，无本项目计算遗留。

- 61557949完成两核心固定年度色项比较，北一21–22 r既有140源中位位置P68 68.38→57.99mas，对象改善区间7.35–21.12%；北三追加r锚点789源69.20→65.44，区间1.78–8.00%。这些是条件位置预测，不证明绝对自行。新增原冻结盲源宇宙的独立光谱零点重拟合入口，保持同一身份／检测及测试年隔离，不按新PM选同源；用于判断色项能否缓解新增源偏差。年度回归升级为零色项真实拟合端到端残差和协方差逐值重现，并拒绝真实不同投影。

- 61557533真实共同色项求解完成：270243训练参考、1436组无新增支持损失，g北向44.719mas/mag；独立QSO三核心完成。年度接口把相同投影的tuple/list误判不同而退出，保留失败回执；统一类型比较仍严格拒绝不同投影，在新版本续年度。A研究控制新增显式物理验证序号配对，固定r对象及其NSC/Xiao比较，防止两个输入的样本不同被当多band收益；原逐输入描述保留。169项原测试通过，新增接口回归后再验收。

- 61556892真实固定暗星同检测年度对照完成：B21–22/22–23的每源中位位置残差P68 66.17→55.80／81.77→66.21mas，按源区间改善7.9–22.3%／1.8–26.3%；A支持敏感性47.51→44.34／63.90→59.00，北一对应区间跨零。不是绝对自行真值/盲纯度。SDSS r去常数WCS残差0.57–0.93mas，A半ULP27.47mas解释绝对近常数差；总误差对发布r误差中位比1.19–1.29且亮端更大，新增centroid-only比值诊断以核查RAERR是否含WCS，不能双计。新g共同色项试验已冻结168项测试后的源码，实际联合拟合/独立验证待Slurm。

- 北一g留出星系独立残差信号支持唯一最小色项研究，预登记docs/chromatic_joint_trial_v14.md：只主连通分量DECam-g二维g-i系数，与原物理组C0零点/参考位置联合拟合，其余分量冻结；不称DCR，不用QSO训练。保留全部原身份/检测/误差，缺颜色显式零特征，不删参考。新增可选稀疏特征及源/组常数退化拒绝，原默认C0返回和运算路径保留；组/色项同步抽样先相加后传播，普通读取器拒绝忽略色项。源码/组特征恢复、退化拒绝和反相关误差抵消3项测试通过，实际全图拟合待Slurm。源与参考颜色误差仍是未资格化限制，不能凭本试验采用正式模型。

- SDSS逐band误差探针扩展：由真实仿射/畸变Jacobian把ROWCERR/COLCERR像素协方差转到ICRS，再单独传播photoField MUERR/NUERR；分别核对r逐band/objc质心误差与已发布RAERR/DECERR，不再乘原生RAERR余弦。70度高赤纬各向同性解析测试通过，验证不会重复cos因子。保留色误差、二维原生相关及同scan多band公共误差未认证限制，实际四场重跑待计算，不先采用D。

- 新增固定r既有源、同一测试检测的暗星年度配对入口：从追加band成员中精确保留原r子集，重放保存的multi拟合，要求r预测也唯一指向相同测试检测；分别报告每位置与每源中位残差P68，按源bootstrap，不按曝光数当独立源。共同参考训练—测试协方差保留，匹配门限条件明确。端到端合成配对重现为零差。真实A模式／1332同成员跨窗图已生成并目视核验；61556674两节点旧额外W2重放、两处成员/星系色项、A修复控制及年度步骤已成功，剩余A曝光/成员后汇总，尚未据此采用新模型。

- 61556295保留一次A控制接口失败：公共contrast_samples记录blind_track_ids要求C0键，known-only入口误给空字典导致KeyError；改传显式空C0目录，真实拟合回归验证strict记录正常且blind恢复仍0。A后续未执行，原失败回执不改。B/N1年度、曝光路线、四辅助核心及SDSS探针成功；B/N1额外r锚点21–23候选2946／837，重现2908／831；非r锚点635／142，重现634／142，均非认证暗星。B最暗新增18QSO东向−3.418保留。曝光路线发现B16／N110条合格支持测量被r对象索引漏掉。新增冻结训练源逐检测光谱成员、邻居／去混叠、未知身份和有限样本区间审计，不据PM相近认同源；端到端测试故意改PM仍只按位置判身份通过。

- 新增原训练／留出静止星系的条件色项诊断：在完全相同held对象上比较常数、色项、色项+星等三个经验残余模型，并记录seeing/airmass/年份条件。QSO不参与训练，不将截距当新band零点，公开仅诊断预测性和对象区间，需共同物理组重解/公共协方差后才可能应用。独立训练／测试合成信号及恒定特征安全测试通过；真实两核心与旧额外源归因并行提交待结果。

- 用户已更新认证，AUTH_OK实测恢复。取回两核心误差/删band年结果，无失败；新权重B21–22 P68 5.454→5.024，北一8.694→9.394且北向−4.297，1σ覆盖0.459，故不采用；g在北一两暗档贡献方向相反，不作band硬黑名单。61556295两节点并行A完整协方差支持敏感性、三核心年度盲验证与曝光索引审计、Y/VR/90Prime预登记辅助QSO和SDSS量化诊断。新增原W2额外源精确复现与band/year原生位置/C0条件影响系数分解，不将新控制源代替旧−3.61/−4.06群；线性闭合测试通过，实际运行待提交。

- SSH现有认证被拒后已通知用户；用户确认更新后恢复连接核验与只读汇总同步，不要求HPSS。独立年份端到端合成测试通过：平移所有测试年位置5角秒，训练身份/参数不变，r既有与无NSCr锚点都实际经过关联/拟合/机会验证。新增固定中央小单元曝光CCD对object索引审计，合成案例验证可计数被ndetr规则漏掉的合格Y测量，不用objectid作真值。按纯band/夜/年份/仪器库存预登记Y一夜／多夜、VR多年、90Prime辅助核心。检查实际photoField A/D为5E，WCS6–23mas近常数差可能由浮点量化解释，新增half-ULP与去常数残差诊断，真实重跑待提交。

- 61555295完成184核心109297678检测库存（七NSC band含Y164827），104核心QSO全部冻结重现，无失败；N1/N3 P68无一致收益。1332同成员跨窗共同图自行差逐值0，为一致性而非精度。A212拒绝组共同平移36.18／18.14mas，内部SE中位1.02／1.01，40926训练参考，509跨子图参考；物理/数值模式原因仍未完全分离。新增仅研究用支持敏感性复制完整pre-SE偏移和抽样，不删除公共位置协方差；新增全年度隔离的全band发现／独立非r锚点、真实SDSS r星等标记与物理足迹／负对照入口。4项定向验证通过，真实暗源试验待Slurm。

- 两普通核心全band W0固定源试验完成，21–22／22–23的B P68=5.890→5.454／11.025→11.839，北一共同图=7.172→8.694／12.784→11.203mas/yr，四组对象区间均跨零；北一r自身北向−3.303，multi−3.435，不归因成仅新增band偏差。实测SDSS WCS逐band重建成功运行，4场r约6–23mas、g约24–48mas残差，尚未验证逐band原点／质心定义、参考坐标与协方差，不采用D。公开真实图已目视检查。新增逐band／全年删组诊断与独立星系方差分解试验；训练需要同夜／跨夜各20对、50物理参考及4夜，否则W0回退，不用QSO调参。分开band-night与全仪器night相关性敏感性，不将未知相关性当作已验证模型；3项新增定向测试通过。

- 相同物理留出星系已实测：北一主分量70633源147.944→148.121mas，独立分量5154源117.469→117.473；北三40534源151.194→152.174，无位置P68收益。北一原本两个规范730／212组，共同图分别映射到0／1；北三622组并入0，旧组全部保留。上条152.870→148.087是原始位置→共同C0，不是旧C0→新图；不据此宣称新解精度提升。新增原1419跨窗源的固定检测成员重放入口，检测相同的新图零差仅一致性检验，独立QSO验收仍在运行。

- 新增明确分开独立位置／整夜公共项／同步参考bootstrap的四参数相关误差拟合器，零公共项逐值重现原IRLS，同夜20次重复解析验证不把50mas公共项除以√20；尚无真实学习参数，不用于采用目录。新增SDSS真实WCS重建入口，以发布光学畸变／DCR／仿射数组检验逐band offset，并分别记录像素原点与颜色来源；不用QSO运动调参。新增3项定向测试通过，实际SAS重建待计算。

- N1/N3共同图已完成：4,637,152条唯一参考测量，无reference身份冲突／同曝光多记录退出；保留1436组但仍有两个参考分量（1224／212组），14组因SE退出。留出跨巡天位置P68原152.870→148.087mas不能替代独立零点认证。新增相同物理留出对象的原图／共同图精确坐标比较与组分量映射入口；61555295两节点运行184核心库存和104核心冻结QSO参考替换，首核心冻结PM重现通过，后续未完成。完整149项测试通过。

- 61554827实际完成六核心全band库存及四个SDSS field探针，原r坐标／TT时间重现到数值精度；A有u、B有VR，六核心未见Y不外推全区。SDSS顺序r→i→u→z→g，各相邻约71.72秒，逐band质心误差与WCS数组实际存在但尚未验证可独立采用。61555065两节点运行N1/N3共同图与A筛除前追踪。新增固定QSO检测重放入口，将同源r参考替换、质量r控制和所有实际NSC band试验分离；两项定向测试通过，尚未实际运行，不宣称新模型收益。

- 增加共同参考输入重投影与可选筛除前诊断：保留所有原检测／参考身份／训练留出hash及原生误差近似，N1/N3写同一投影的新分片；原参考求解默认不变，可另存剪枝后组、bootstrap SE门槛前偏移与每组退出原因。指标为同物理组一致性、留出残差与A支持退出链，不能把共享图机械零差当独立精度。重投影身份保护、诊断开关数值不变两测试及11项参考定向测试通过；实际联合解与A完全复现待Slurm。原曝光级C0与额外band常数参数退化，后续校正需独立可辨识信号，不用QSO验收样本调均值。

- 新增全band库存与真实SDSS逐场探针：库存不按滤光片名称删样本，分别报告原生位置/时间、SNR、致命标志、形态去混叠提示及原参考支持，不把候选当合格天测。探针读取实际photoObj/photoField的TAI、offset、逐band质心误差和WCS数组，核对原r坐标/时刻；其他SDSS band在误差传播与留出验证前不采用。源码审阅确认原参考星系可含全部NSC band，而旧追加候选仅g/i/z，不能混淆“已标定”与“已入源拟合”。识别按目录object r<24索引产生的潜在发现选择偏差（尚未消除），后续曝光路线须单独审计。py_compile及未知band/高SNR缺误差/饱和保护测试通过；真实计算待Slurm。

- 从干净且与origin同步的5fba219建立experiment-a-v1.4-allband-astrometry，恢复git/WORKLOG/PLAN并阅读v1.2/v1.3报告、方法审计和主运行调用。NERSC BatchMode认证有效，主workspace继续PScratch。新八步PLAN保留原计划快照，更新PROJECT_CONTEXT；目标为真正全band而非旧g/i/z扩展，先共同物理组参考和A筛除前原因，再科学消融。旧north_two已打开的事实不变。尚无本轮真实结果，下一步Slurm库存／联合图／筛除追踪及SDSS实测。

## 2026-11-18

- 八阶段研究收束：完整新增226.96288平方度／256核心792,656 W0，共同QSO7717／2288；单run较Xiao差6.77%／4.88%，多run改善20.36%／26.91%，保留区21–22单run负结果复现。1332同检测跨图源存在局部1–2mas/yr差，A12核心11.970平方度无参考支持，非零源核心214.993平方度不能称图像完整覆盖。根据冻结判断不启动全覆盖正式生产；保留C0，下一最小研究是共同物理组参考解和支持稳定性，不自动进入B。更新PROJECT_CONTEXT、PLAN、AGENTS、方法／质量／外部暗星说明、中文报告和三张最终图。
- 61522700完成144项测试后的空源读取修复实测：全256核心归属越界／精确重复／跨核心0.05和0.2角秒近邻均0；另记诊断源码及原解封SHA，不改源数据。机会审计解释N2低留出重现：全部芯片覆盖128／46个训练源，而真正有支持合格曝光仅覆盖7／10，重现7／8；不能判为95%／83%预测失败。B最暗76具备合格覆盖、70重现。A支持年实际0，不是缺少真实数据。原失败回执全部保留；实际新审计通过，无本项目计算作业遗留。

- 针对保留核心留出重现低的问题新增只读机会审计：在已保存训练预测上分别计算全部r芯片、有参考支持组及实际取回且合格曝光的足迹，逐层计数取回r、原生误差、SNR和参考支持。预计区分无可用测试数据与预测失败；不重新拟合、换年份或挑样本，若档案／支持缺口主导则不据此宣称恒星运动方法失败。py_compile通过，实际审计与修复后的全256核心归属审核待Slurm。

- 跨窗完成1419组唯一同源、1332组完全相同检测；30–31度带固定输入145源东向差−2.174mas/yr，32–33度304源北向−1.381，另有两带各5个QSO支持差异。四个年度试验均完成；A在最终图下校准支持年为0，不是缺少真实观测年，N2几何覆盖与极低重现率需追溯可用曝光。后续归属审计因零源CSV列推断object而isfinite报错；显式数值dtype修复，不改任何源值。新增诊断可明确绑定原冻结源码，保持原解封回执不变并另记诊断源码SHA；零源及原冻结根目录防变更测试通过，完整144项通过。该修复不是模型重选或重新盲测。

- 61522336按9ed2950冻结决定及406eff2评估源码生成解封回执e1048955，取得north_two 58.720平方度／147,204 W0；21–22共同1453的Xiao/C0为6.894/6.955，单run665为7.275/8.129，多run788为6.554/5.902，最暗共同209为11.645/10.938。全新增226.963平方度792,656 W0，共同7717/2288，普通负结果保留。阶段后控制驱动用整字典比较而未允许新增参考分量分层，导致已完成汇总后的AssertionError；逐一递归核对所有旧字段实际完全相同，修复仅私有控制脚本，原解封回执和源结果不变，61522493续做年度／归属验证，不声称重新盲测。

- 同步并通过去标识检查的完整开发区168.243平方度、645,452 W0汇总，普通单run相对Xiao两档约差5.6%／5.1%，多run改善25.1%／27.0%；形式协方差预算三核心最大复现差0，普通区参考bootstrap份额很小，但不代表未建模零点可忽略。跨窗12个拟合均完成，私有驱动误把refs写作references导致后续审计退出；改正路径后只复用已完成拟合续审，不重新取数、不覆盖旧回执。

- 增加最终大区参考图下的r-only整年留出入口：以合格NSC r实际独立曝光选择中间年，先排除全年NSC再建训练关联，冻结训练身份后查询留出；复用已有query_unique的一对一排他规则，记录竞争退出、真实芯片足迹及四个位置扰动对照，预测方差包含训练／留出公共参考相关项。科学指标为暗端条件位置残差和误差覆盖，不能替代绝对自行真值；不改C0。两项元数据选年／排他测试及142项全套通过，原三核心与预登记保留核心待最终图实际验证。

- 完整独立批61520583完成：256核心／预登记226.963平方度，取数50:46、拟合10:31、总79:18，保留窗仍未解封。新增跨大区同足迹比较配置，仅用已登记N1/N3边界6条真实相邻带；星系按相同输出带裁剪并核对物理观测组，避免把halo差异归为参考系差。3项跨区定向测试通过；下一步Slurm实际比较，不改C0源结果或最终测试规则。

- 新增冻结控制源的形式协方差分配诊断，逐一复用保存的检测身份／顺序并核对原all_SDSS运动及误差；按原IRLS有效方差sigma²/weight，分开SDSS发布误差、NSC发布误差、逐检测底噪及参考bootstrap，再整体传播到ICRS。目标为判断普通区下一步位置改进优先级，指标为方差份额；只解释模型预算，不当作实测因果或PSF可实现收益，不改任何源结果。方差闭合和两历元解析份额两项测试及140项全套通过，真实三预登记代表核心待Slurm；任一复现不符即停止该诊断。

- 在north_two仍密封时冻结最终评估／生产判断文件：唯一采用C0/W0，固定星等、实际run／时基／仪器／参考分量／形态分层，比较共同源及盲子样本；0.5目标与模型区间／空间认证分开。生产根据普通区可复现精度、误差或有效源数收益及区域质量判断，不设方便的统一改善倍数，不因测试结果改参数。A/B最终共享参考图已完成，A32核心拟合与剩余取数并行，输入／配置／版本不变。

- 跨大区差分增加完全相同检测子集与变化检测子集的独立统计，避免把参考系变化和时间采样变化合并归因。目标指标是固定输入的ICRS位置／自行差，输入变化组仅诊断；无充分同源支持则不认证。3项定向测试及py_compile通过，未改变任何源拟合；实际相邻北窗等待完整参考图。

- 61520583内完成80核心361,955源几何审核：越界／精确重复／跨核心0.05和0.2角秒近邻均0，未读保留窗；分量汇总显示A最暗两分量C0／Xiao为8.701/8.895及11.612/14.115，B为9.643/10.994及11.075/11.285，差异与覆盖／采样共变，不当作零点因果证明。新增去标识两摘要和中文解释。新批输入A全部32核心完成，依原00a9581代码提前提取A参考并解同一最终共享图，与其他窗口取数并行；主阶段随后按相同回执复用，无科学参数变化。

- 新增独立区几何审核入口，先过滤密封窗再读逐源文件，核验实际参考图SHA、源数和J2015.5半开核心归属；跨平面近邻只比较逆投影后的ICRS运动，避免裸切平面差造成假失配。复用已有近邻代码，原单平面默认保持不变；新增不同投影同物理速度及密封零访问测试，py_compile通过，全套137项通过，真实80核心审核待Slurm。该项不改变拟合，指标为重复候选、越界和物理运动一致性，发现问题先调整归属／参考质量而不扩大生产。

- 61520583先复核旧40核心220,742目录行逐值相同，80非密封核心仪器元数据全部可验证；135项完整测试通过，新分析的旧分层全部字段不变。实际90Prime+DECam共同QSO为567／16，并非纯90Prime；最暗样本仍少。按原几何64格226.963平方度继续剩余39格，不因北窗负结果删区，最终保留窗未读。汇总增加实际参考分量分层，形态域外值归未知，保持共同源分母；6项定向测试通过。实际方法审计纠正shape<0.8退出与非有限值未单独拒绝的区别，保留基准，不推断未测污染数量。

- 61519759完成全部100核心90.741平方度：fit39:19，总42:01；非密封80核心74.227平方度361,955 W0。共同QSO3058／1220总体改善11.19%／6.91%，3个物理块区间均跨零；单run仍略差，多run约28%改善。A/B各2参考分量，北一／北三各1，不能声称整窗单连通。盲最暗413/1312保留，不解释为全部暗星完整度。第二批图已目视核验。辅助观察步61519759.2的等待上限退出不代表主任务停止；.5在主分配结束时取消，只复用了100个已完成回执、没有重拟合，未将其未完成汇总作为结果。最终扩区包装将先复核旧40核心与实际仪器，再执行预登记剩余39格，密封窗未读。

- 61519759内0ed2f96真实单核心复现完成：7,789源全部目录列、科学汇总、QSO与删组记录完全一致；1,099,575条真实检测掩码相同，哈希查询0.032秒，整核心69.58→57.08秒（不是微基准313倍的整流水线提速）。增加预先冻结的0.8 QSO形态分组元数据，以固定共同源诊断宿主／源选择，不改任何拟合；缺形态单列，不能据此挑最好子样本。密封窗未读；最终测试回执补绑定全部Python方法源码。

- 运行瓶颈定位：calibration_groups返回object字符串，已检查NumPy in1d源码，该类型逐组全表比较；多个C0验证步骤在数百万检测上重复该路径。改用已有pandas的哈希成员查询，仅改变资源开销、不改变科学选择；10万检测／2500组基准1.457→0.00465秒、掩码逐值相同，134项测试通过。实际同源目录／QSO／参考掩码复现是采用条件，任一差异停止采用；原61519759继续计算，新版本单核心Slurm验证待运行。

- 补齐连续C区分星等空间均值／支持图（仅现有实测公开汇总），NSIDE16绘图、NSIDE128组织不变；N<5不画均值，模型区间包含零用斜线标识，明确不能据此认证空间系统项。py_compile及真实渲染通过，图已目视核验。作业61519759最后三个核心进程实查持续约97–99% CPU，属真实验证计算，未重启或误报停止。

- 跨大区诊断只对至少共享两条真实测量的唯一星源候选计算运动差，不以PM相近确定身份；星系差分限制到对应源拟合实际采用的参考图分量。这样测量跨图变化，不把不同规范的孤立分量混作公共零点。py_compile及两项定向验证通过；实际相邻窗诊断仍待新增面积完成。

- 将用户主workspace约定固化到AGENTS、PROJECT_CONTEXT及忽略的个人配置，代码／缓存／日志继续PScratch，不追加Home数据。新增正式产品质量字段现状：区分已保存完整状态协方差、共享参考项、观测支持与尚缺的跨图协方差／空间认证；该文档不宣称正式产品已完成。132项测试通过的源码里程碑为dff4d67。

- 61519759已取得4节点（192GiB／节点、4路拟合／节点），从PScratch新代码eaf9f02运行90.741平方度C0恢复；尚未读取north_two结果。61519473案例图成功并目视核验，B示例仅2个留出r位置，北一无该年r检测，报告明确支持限制。新增跨大区审计只比较不同真实投影／图的实测同源差异，不将异步参考bootstrap配对或把共享数据误差当独立；用于检验是否已有可认证的拼接质量，不足时保留not_certified。py_compile及两项投影／同源去歧义测试通过，真实跨图结果待运行。新增最终测试显式SHA绑定释放与缺失回执的访问前拒绝；仪器分层由实际校验chips追溯，不按窗名推断。全套132项通过。

- 61517033在两小时上限TIMEOUT，取数100核心、参考100核心及五窗共享图均已完成；非密封80核心有40完成、3运行、37未开始。深重复g区域的未采用多波段年度扩展拖住拟合队列，不能当C0失败。新增明确annual=0开关（默认1保持旧行为）和仅重拟合入口：核验原配置／输入／参考SHA，只读复用共同图，在新版本目录以4节点续跑；不重下数据、不修改旧回执、不读取密封结果。bash -n及8项缓存／密封定向测试通过。主数据与后续代码快照均PScratch，不新增Home数据备份。

- 61518489完成成员审计及盲评估复现：三场全部已匹配训练成员均无已知错误／未知／常用坏标志，额外源零点偏移仍在；A 7,789源旧目录所有列逐值相同，新盲记录有效。最暗19/43可用、同18源known/blind的P68相等，不能将删样本造成的改善归于算法。此前61518303的私有驱动因Python字符串换行转义在解析时退出，未开始拟合；改用chr分隔的驱动后成功。新增中位附近代表性案例轨迹图入口（只诊断已有模型，不重拟合），py_compile通过，真实渲染待Slurm；少于5颗QSO的空间单元只保留支持数，不输出不可靠均值。完整测试129项通过，README列明pytest开发依赖与线程限制，后续准备回执保存实际软件版本。

- 用户澄清主workspace为个人PScratch：数据继续全部PScratch，不往Home追加数据备份；HPSS不作为科研推进前置。Home实测37.27/40GiB，HPSS客户端未初始化、要求交互登录，未读取／编辑认证文件。后续计算代码快照也放PScratch，已有运行的Home代码和旧冻结小归档保留不动；较大数据长期持久化留作独立待办，不因此暂停科研。

- 61518034足迹／位置扰动审计完整重放三核心，所有既有误差参数、QSO比较、固定源及年度指标在1e-7内保持不变。A最暗83个额外训练源均无测试年r芯片覆盖，0重现不能解释为失败；B最暗1109覆盖、1078唯一重现，四次31.6角秒扰动各仅1–3匹配，但仅估计测试位置偶合。新增光谱子样本暴露B最暗18颗东向中位−3.61及北一21–22的26颗北向−4.06mas/yr，不能因留出位置好就采用。追加保存轨迹的逐检测成员与标志位审计，不重拟合，未知标签不视作正确，避免把错关联和位置系统误差混为一谈；源码明确C0/W0并未额外应用quality_flags硬切，该事实补入实际方法。模块py_compile通过，真实成员审计待Slurm。

- 后续分批入口支持经Slurm分配的节点数及按阶段独立并发，默认仍2节点／每节点2路；取数逐核心私有日志保留，避免混合查询输出丢失失败上下文。第二批取数实测峰值约84.7GiB，后续需增加内存余量，不能按典型稀疏核心估算深g重复区。新增最终池化的真实观测连通块重采样，少于三块不产生空间区间；保存W0盲源与已知位置QSO的事后身份映射和标准全协方差，在同一恢复子样本比较C0_known/C0_blind/NSC/Xiao，旧私有记录未存映射时明确不可用，不能记成零恢复。源级元数据增加实际曝光与18UTC夜；默认运动模型和筛选不变。历史未知与盲源同子样本两项测试通过，真实单核心复现待Slurm。

- 61517476取得91核心10,438 QSO、495,371个组外位置残差。普通21–22/22–23形式误差尺度诊断约0.84/0.89及0.79/0.91，重复带为1.23/1.09及1.04/1.05，方向不同，不能统一缩小50mas底噪。普通最暗北向模型均值1.07mas/yr、95%−0.18到2.31，不能认证0.5目标。独立A/B/北一误差和多波段结果不稳定，北一21–22 W0r→multi为6.141→7.916；保持C0/W0，不采用新模型。A整年可测试范围极小（最暗仅6位置），新增可选CCD足迹和四方向31.6角秒位置扰动控制，仅补诊断、不改任何默认拟合或门槛；125项全套通过，完整足迹重放与空间分星等图待运行。修订单位文档中v0.1示例门槛的历史标记，避免误当现行W0。

- 61516899完成91核心全部真实残差输出。61517476在原interactive两作业提交上限释放后启动三处独立误差／多波段及空间池化；此前第三项salloc返回QOSMaxSubmitJobPerUserLimit，未请求新账户或干扰其他作业。公开预查文件曾仍为早期四窗196.407平方度副本，现从实际运行目录同步五窗226.963平方度原件，SHA与首批选区回执完全一致；实际选区和取数始终使用正确原件，无PM选区。新增元数据NSC整夜二分的诊断拟合选项：不恢复被移除波段，不改默认W0；差分明确计数共用检测／独立NSC组及非零方差的归一化误差，零方差不冒充误差已校准。整夜分离、共享SDSS和共享协方差抵消7项定向测试通过。

- 第二批61517033按原226.963平方度候选池名称顺序扩展，每窗最多四父格；不按新区PM选区，累积统一图和旧核心重拟合。新增全C空间汇总：逐QSO复现原消融、同步抽样传播到ICRS、NSIDE16及真实时基／run分层、源级误差独立二分诊断；物理组敏感性与删组仅作各自证据，不把模型区间自动认作0.5mas/yr认证。位置残差身份跨核心显式区分，避免本地QSO索引重复假合并。新误差试验保存四模型全状态ICRS，旧试验切平面默认不变；发布目录标准运动正向Jacobian恢复。全套124项通过，真实空间汇总和独立A/B/北天仪器误差试验待运行。

- 后续独立区汇总只计算标准ICRS推断，保留回执／归属检查和每核心QSO计数，不重复计算切平面推断或拷贝逐核心全套QSO/Gaia分层指标，避免公开汇总随面积膨胀而无法审阅。原完整首批与私有回执保留；密封区测试和累积选区测试6项通过。

- 首批61516858非密封汇总：14.984平方度78,688 W0，21–22/22–23共同QSO=593/270，C0相对Xiao改善5.07%/1.21%对象区间均跨零；单run最暗189颗9.693 vs 8.750为负结果。公开图已目视核验，标准向量转换正确，north_two无读取。四窗参考图连通且资源足够，继续预登记顺序，每窗最多新增四个2°父格、扩展共同参考图并重拟合旧核心。新增按原回执和参数核验的只读缓存复用；多父格保留全部分片、固定名称顺序测试通过，全套122项通过。全100平方度残差/协方差61516899八路运行中。

- 首批61516489五窗18.092平方度、20核心完成取数→参考→共享图→拟合。新增独立区汇总在打开任何结果前排除north_two，按真实SDSS run和NSC时基分层，采用标准ICRS三目录严格共同源。源码审计发现新增私有QSO的NSC/Xiao反投影误用逆Jacobian；修正为正向乘法，旧切平面及冻结拟合不变，汇总从保留的原切平面数值重建并忽略错误私有字段。高赤纬原生目录运动恢复及密封区无文件访问测试通过；PYTHONPATH=src、OMP/BLAS单线程全套120项通过。元数据年份改用原始TT MJD转UTC字符串，避免闰秒datetime64不支持。下一步真实汇总验证、资源和图质量审查，未预判首批科学收益。

- 两节点首批驱动分阶段写只追加回执：prepare→fetch→references→共享图→fit，取数／拟合每节点两路，参考图每窗统一。2025 FITS扫描与取数并行，并在引用其区域子表前等待核验完成。所有实际命令运行于Slurm分配节点，内层作业步显式overlap仅用于已分配CPU范围的流程调度；失败保留原缓存和阶段事件，首批科学复核前不启动后续批次。当前117项及参考空分片保护合计118项单线程测试通过；Scratch使用7.759TB/20TB、文件3.57M/10M，interactive限制4小时／4节点，资源已实查。

- 61515446锁定首批五格18.092平方度，约546万NSC测量（不含缓冲重复）按20个1°分片取数；优先新SDSS run，A格无新run，348个保守旧run清单与共享关系明确，不能称五区完全统计独立。在查看任何新区PM前，全部已选north_two保留最终测试，拟合可写密封输出，模型选择前不查看该区任何PM／残差／产出指标。新QSO私有回执附标准ICRS运动和误差、UTC18夜与真实日历年、实际时基；既有切平面数值不变。修复无覆盖参考分片混合dtype可能破坏布尔训练划分的问题，显式bool和字符串误标保护通过。与Xiao严格共同源的北侧78颗r22–23 QSO，W0r／W0multi／Xiao=15.528／13.800／15.243，仍待独立区域和公共组验证。

- 新增首批准备／分片／参考／拟合入口，把预先登记的2°格拆为1°输入，按节点轮转并在每节点两路取数或拟合。配置和参考清单为绑定选择回执的确定输出；每窗共享物理参考图。`legacy_regions.py`一次只读扫描实际2025 FITS，保留PM_SOURCE和原生数值，完整父文件SHA与输入文件状态检查，原文件只读；CSV仅NERSC。合成FITS测试覆盖大整数ID、字节序、Gaia/DESI标签及裁剪，分片面积测试通过；不生成本地真实数据。运行状态和机器路径存未提交 `configs/local-v13-state.json`。首批选择与保存拟合的共同三目录比较已以Slurm提交，等待回执锁定首批后取数。

- 91核心整区消融61512240完成：10438颗合格QSO、7071条原控制解最大PM差0；普通21–22一次／全部SDSS=13.395／12.684，重复带6.980／3.670。普通重复增量5.31%(run区间1.94–9.11%)，重复带47.42%(46.88–47.62%)；普通相对Xiao仍差4.19%。正式中文报告、完整统计和图已更新，图目视核验。61514306完成修正贡献者计数后的两区误差、真实位置残差与377个相邻同源标准ICRS/协方差一致性（同观测复用，非独立精度）；作业7:10、峰值3.54GiB。归档两SHA与冻结一致。五窗候选226.963平方度64格，新增实际run复用清单与首批选择程序，尚未读取新区域PM。新增保存拟合的严格共同发布目录比较，无需重拟合或改动模型；原C0分组评分默认行为不变。一次本地无限制线程全套在sklearn原生DBSCAN段segfault，单线程OMP/BLAS后115项全部通过，确切原生库原因未定；NERSC始终单线程。若复发隔离sklearn线程运行环境，不改科学选择掩盖失败。

- 相邻区比较增加共享物理检测的线性响应与同步参考抽样差分，避免对同一测量两次拟合简单平方和；标准输出的诊断模式保存影响系数和参考状态抽样，普通模式不加这些大字段。统一到每对源的公共切平面比较ICRS坐标与运动；当前差分明确要求原始测量参考平面一致，不将缺失的跨平面测量协方差猜为零。三项定向测试验证相同测量和参考误差消去、非共享测量噪声保留及冲突误差拒绝。真实相邻源取数已到NSC完整分片，等待最终回执及新版拟合。

- 两普通区真实误差试验返回：NSC两轴scale约0.5、floor约24–33mas，SDSS约1.1–1.2和40–48mas；QSO精度无跨区稳定收益，维持W0。北侧181颗r21–22 QSO多波段W0 P68=11.880→11.002；81颗r22–23=15.539→13.536，均为对象bootstrap提示，仍需物理组和独立区域。北侧2017共同留出最暗只有13位置，南侧仅两个NSC年；新增多波段最暗613/737重现尚无充分零点／污染认证。审核发现error reference_count统计包含未贡献配对的参考源，已改为实际贡献者并强制至少50物理参考源，防止少数源的多对假装独立支持；参数预期不变，须新版复跑核对后发布。新增QSO整组留出位置诊断、同步参考抽样的跨源均值协方差、相邻区私有影响系数输出与选项冻结。全套108项和新增单源多对保护定向测试通过。

- 三核心440颗20–23等QSO中299颗21–23等的C0复现为零差（旧回执与曝光集合核验，旧输出无逐QSO检测ID，限制已写明）。共同普通21–22等206颗：NSC-only／最早SDSS／全部SDSS／Xiao P68=54.770／12.955／11.880／11.540mas/yr，对Xiao无显著改善。新增中文v1.3报告和真实先导图，已目视核验。61512240正八路运行91核心整区消融；同节点辅助试验做两普通区误差／多波段，原C0不改变。纯几何排除旧足迹后只有196.407平方度，故保持门槛新增第三北窗候选，未读取新区自行。公开仅传回去标识汇总。

- 61512120完成三处真实QSO消融，三处均生成汇总和版本回执；逐对象冻结复现待池化程序核验。新增受版控的可恢复批量入口，避免临时SSH嵌套引号造成的部署失败（未开始批量运算，旧结果未修改）。`independent_selection.py`仅读取几何、谱QSO位置与旧研究足迹，整格保守排除旧区及缓冲，按实际覆盖预选并明确星系支持尚待首批验证；RA回绕／高赤纬与旧足迹排除两项测试通过。北天纯几何61511963已在计算节点运行。

- 新增 `condition_error_trial.py`／`condition_holdout.py`：按巡天、仪器和波段，以未参与C0的留出星系再作物理身份二分，学习两轴scale／floor，另半及QSO独立检验。训练的配对方差显式加入同步参考差的已知方差；原调用默认不变。固定W0训练对象、检测和同一留出r位置比较四种权重／波段方案，预测误差保留训练—测试参考相关性。新增独立组／夜配对、物理源隔离、整年无泄漏和公共平移消去测试，全套104项通过。真实误差模型尚未采用，等待消融与两区Slurm结果。debug受其他项目用户并发额度限制，已取得interactive计算节点61512120运行原Canary，原pending备用任务已取消。

- 首批shared Canary排队约5分钟后仍为PENDING/None，已核验desi账户支持debug，改申请单CPU节点20分钟并在节点内并行三处，原shared仅在仍pending时取消，未影响其他项目。冻结两处普通开发区与四窗纯几何独立候选池；候选不是已取回有效面积，旧研究足迹须剔除。新增预登记协议，模型采用需独立QSO／星系／年份复现，Gaia暗端与盲目录限制保留。

- 增加 `standard_motion.py`：在固定稳健权重下补全4×4独立与参考bootstrap协方差，同步抽样保留跨轴及位置—自行项；逆gnomonic速度及全状态Jacobian转换为每源ICRS，并保留旧切平面输出。`continuous_fit`新增私有标准输出、核验两轴误差与冻结算法相等；共享图增加投影中心绑定及混合平面拒绝，旧NPZ缺字段时明确兼容(350°,0°)。全套100项测试通过，含独立球面传播、高赤纬／RA回绕、Jacobian、公共平移和协方差一致性。真实相邻区验证尚未完成。消融Canary作业61511424三项仍排队，未据此填写科学结论。

- v1.3 启动，从干净的 `13d4e29` 建立 `experiment-a-v1.3-observation-conditions`。完整阅读四份指定文档及五个核心源码并追查实际调用；NERSC认证有效，原结果与Home归档存在。新增 `method_audit_v13.md`、冻结旧PLAN、八阶段新PLAN与AGENTS约束；明确当前ICRS自行与完整协方差缺项。`continuous_conditions.py` 固定QSO检测开展NSC-only／最早SDSS／全部SDSS及原位置对照，解决普通区精度负结果的归因瓶颈；验收为复现旧C0及独立条件分组，不改善则保留负结果。`py_compile`和3项定向测试通过，真实Canary待Slurm。

- 为 GitHub 审阅导出可浏览的完整区统计视图，保留 91 核心的主要诊断和四个总体扫描带，记录原压缩汇总校验和。`continuous_overview.py` 直接选择已有字段，以逐项等值验证。压缩读取逻辑在 io 中供绘图和导出复用，图表普通入口与全套 92 项测试复核。

- v1.2 最终交付核验。100／100 格、91 核心和 384,232 个 W0 完成，主科学与边界共 187 条最终 Slurm 回执成功，关键汇总 SHA-256 一致。全区最暗共同 QSO 2,267 个，C0 相对 Xiao 改善 20.7%，重复带 44.6%，普通区 4.2% 区间跨零；普通区 21–22 等恶化。四幅实测图目视核验，完整中文报告、PLAN、PROJECT_CONTEXT、README 已更新。补空目录审计的回归保护，全套 92 项测试通过。61483070 将 7,411 个逐源结果、参考解与查询／版本回执归档到 Home 并逐成员核验。61483658 另持久保存 2025 年 C 区参照子表，解压 SHA-256 与原回执一致。公开同步只含汇总、图和代码，下一轮问题保留在 PLAN。

- 91 核心 W0 与最终汇总全部完成，384,232 个解，100／100 格回执均验证且共用同一参考图。61481846 几何审计用时 33 秒，越界、精确重复位置和 0.2″ 跨核心近邻均为零。公开审计计数字段改为 `catalogue_count` 并接入现有脱敏检查，避免总数键与逐行记录键混淆。补整区边界地图，核验同图匹配，修正配对图样本数与标题重叠，实际数据图已目视检查。91 项测试通过。

- 增加 `continuous_ownership.py`，从最终逐源输出复查统一参考历元的区域归属、同图回执及跨核心近邻候选。科学瓶颈是几何铺满后仍可能出现重复输出，验收为所有源位于责任区域，近邻仅列候选待核查。新增 RA=0 回绕与同核心排除回归测试，两项定向和全套 91 项测试通过。公开汇总采用 gzip，绘图入口实测兼容压缩和原 JSON，保证完整统计的可重绘性。

- `continuous_plots.py --comparison` 增加冻结扫描带的三路同源 P68 及配对收益图，解决仅看空间图难以区分扫描条件收益的问题。指标沿用同一份汇总及物理 run 权重区间，以逐项数值对应为验收；不据图调整筛选。先导实测汇总绘图及 89 项测试通过，最终图待整区汇总。物理边界 91 核心全部完成，W0 并发上限已增至 20。

- 61466720 完成 91 个核心参考清单，覆盖冻结的 100 格。61466721 的全区共享 C0 图用时 14 分钟，Slurm 峰值约 93.9 GiB。24,965,534 条输入去重为 20,604,984 条，一个连通分量支持 3,580 个组，205 个组无支持。留出跨巡天位置 P68 为 145.96→138.96 mas，直接跨核心／HEALPix 仅 22／32 对且 P68 增大。61466722 的 W0 和 61467873 的物理边界并行启动。89 项本地测试通过。

## 2026-11-17

- 61472395 完整审计 100 格清单，41 格取数、37 格参考有可验证摘要，整区共同图拟合仍未开始。之后密集 c_06_00／c_07_00 的 61468758／61468759 均完成，合计核验 9,295,855 条含缓冲 NSC 测量。先前脚本已启动的 c_06_04 由 61472459 复用完整输入补提 403,876 条参考检测，脚本修正后启动的 _22 从取数到参考正常完成。批量数组上限实测升为九路。

- 首两格生产窗口取数完成。c_08_02／c_09_02 的 22／8 个窗口回执各核验 987,049／367,373 条 NSC 测量，计数与取数摘要校验和通过。两格在参考提取时因部署脚本漏传天区而退出。补齐参数后，61471509 复用 c_09_02 已完成取数，47 秒完成 71,920 条参考检测提取。61471679 复用 c_08_02 取数回执，46 秒提取 148,814 条参考检测。61466720 也可回收已有完整取数但缺少参考回执的批量核心。修订脚本及原版保存在 NERSC 持久归档。c_07_01／c_07_02 因预计超时加入条件续跑 61471183／61471239。

- 61470523 核验整个 c_02_00。六个窗口查询共 276,383 条 NSC 测量，混合的 317,382 条标准化检测和 68,481 条参考检测严格逐字段相等。取数调度器按是否已有目录及回执版本选择路径，启用时 24 格已有目录、57 格待取。原调度脚本和新配置校验和均已保存。

- 61470355 两个真实 NSC 分区的冷查询对照，35,959 和 49,546 行的检测 ID 一致，字段数值符合 pandas 的比较容差。独立计数与读取合计分别 93.74／70.03 秒，合并窗口计数 50.19／47.93 秒。实现显式启用的窗口方案，空响应及截断回退独立计数。89 项本地测试通过，独立整格复核已以 61470523 提交。

- c_00_04 原数组 61466719_32 在 41 分钟为 21／140 分区，按已观测速率可能超时。61470385 仅在原任务失败后从旧回执续跑，参考提取清单已接入依赖。

- 61469961 重放正式整区汇总命令，校验四个输出并渲染诊断图。100 格清单覆盖快照为 30 格取数、27 格参考，只有两个试跑拟合进入 W0 统计（5,733 解）；接缝使用 16 个参考核心。Slurm 耗时 143 秒，峰值约 2.57 GiB。两项密集续跑推进到 59／104、56／105。

- 61466719 达到数组并行上限后，用 `scontrol update JobId=61466719 ArrayTaskThrottle=8` 将上限从 6 调至 8。已实测新增 _15／_16 启动，主数组 8 路，两项密集续跑同时运行。每格 NSC 查询仍为单线程，原查询回执与缓存沿用。核对时密集续跑为 55／104、51／105。

- 61469692 在扩展参考图上并行复核 c_02_00 与 c_05_00，成功输出 3,459／2,274 个 W0。单核心约 44／165 秒，峰值 813／1,495 MiB。后者完成 2017 年留出，前者年份不足。密集续跑 61468758／61468759 已在两个节点推进到 50／104、47／105，新增参考回执已到 10 格。

- 61469606 用整区固定版 C0 解算 16 核心的 3,737,677 条参考检测。24 工作线程的求解用时 92 秒、峰值约 12.2 GiB。去重后 3,579,022 条，两个分量支持 1,763 个物理组；34,084 项留出跨巡天位置差 P68 159.93→147.41 mas。参考资源试验独立于整区拟合。

- 61468758／61468759 仍待共享资源时，将每项内存从 32 GiB 调到 24 GiB。已完成的 654 万行 NSC 密集取数实测峰值约 13.2 GiB，24 GiB 留有余量。Slurm 显示每项调度 CPU 从 18 降到 13，时限仍为 2 小时 45 分钟。

- 61469526 核对全部七核心 W0 行数。22–23 等普通区／重复带时基中位 9.91／17.96 年，两轴形式误差 9.10／9.05 与 3.30／3.28 mas/yr。逐源文件留在 NERSC。整区汇总 61466723 使用同一版本，86 项测试通过。

- 全区 W0 汇总增加已通过门槛的实际时基与形式误差，按星等、地理扫描带和单／多 SDSS run 对照。校验逐源输出的回执并核对计数。86 项测试通过，准备从冻结的先导拟合复算。

- 61466719_4／_5 确认为 TIMEOUT，退出前已核验 45／104 和 46／105 个 NSC 测量分区。两个续跑依赖均已满足，61468758／61468759 等待共享 CPU 资源，检查点保留。其余分片继续，新增参考回执已到 8 格。

- 61468830 核验全区进度截面。26 格有取数回执、23 格有参考回执，七个新格共读入 3,790,147 条含缓冲区的 NSC 测量。单格成功取数 8.9–26.8 分钟，峰值约 0.9–2.9 GiB。整区汇总已采用同收据核验，85 项测试通过。

- 覆盖审计按取数、参考和有支持的拟合分阶段核算。小型取数／参考摘要核对输出校验和，记录每格 NSC 读入量、耗时、峰值内存和参考支持。保留旧预查作为时间截面。85 项测试通过。

- 61468747 精确重放东南旧接缝。七核心共享参考图在三条真实共边线段上取得同分量条带残差，东向差 −29.08、+33.79、+36.19 mas。整区汇总切至核验版本。85 项测试通过。

- 61466719 的 c_06_00／c_07_00 仍受 45 分钟时限约束。各预设一次失败后续跑 61468758／61468759，保留全部查询和旧回执，61466720 已加入两项依赖。

- 整区汇总增加实际共边线段的留出星系条带诊断。用参考图的输入校验和绑定统计样本，同一星系只计一次，同分量两侧分别给出样本数，五颗才报告差值。85 项本地测试通过，准备在已有相邻核心上核验。

- 61468693 成功从七核心的直接或合并分片回执重建仪器来源，逐组复现此前对象数和径向 P68。普通区 141 颗及过渡区 41 颗最暗严格共同比较均只含 DECam，重复带 164 颗中 1 颗兼有 90Prime。更新 61466723 的汇总代码，84 项测试通过。

- 61468651 发现三处历史合并核心的芯片表保留在输入分片。仪器汇总按合并回执的输入校验和追溯子分片，保留元数据缺失计数并复跑。

- 整区仪器分层接入共同对象汇总。拟合回执绑定原始芯片表，按实际 NSC exposure 查仪器并标记缺失，同根地理扫描带保持一致。验证计划先复算已有七核心，比较历史仪器样本数和 P68。

- 61468153 在同一批 QSO 复现三路 P68 点估计。普通场相对 Xiao 的最暗档收益 4.47%，SDSS run 加权区间跨零；重复带收益 54.50%。更新待运行的整区汇总版本。两处正在运行的密集分片超过百个 SQL 分区，Slurm 拒绝延长运行中的任务。16 个尚未启动的密集分片时限改为 2 小时 45 分钟，保留原输入和查询缓存。

- 连续汇总对同一批 QSO 增加配对 P68 增益区间，按实际 SDSS run 次数另做分层。各方法共享物理组抽样权重并用分批矩阵计算控制内存。83 项 Python 测试通过。

- 61467780 完成两块物理接缝试跑。152,263 条核心留出检测中，得到 SDSS 同 run/camcol 相邻 field 的 56＋57 个无歧义重复对，两场 P68 为 39.19／43.27 mas。NSC 同曝光没有合格跨 CCD 对。82 项测试通过，整区边界数组与汇总提交为 61467873／61467874。

- 61467721 试跑发现 NSC 边界检查固定要求两个模型。改为按传入模型求共同支持，保留旧 C0/C1 比较。新增单模型同曝光双 CCD 回归，确认物理零点在位置差中抵消。

- 实现连续 C0 的留出物理边界诊断。用已有归档字段和物理组提取 SDSS 相邻 field 原始重复及 NSC 同曝光不同 CCD 的匹配。保留样本和覆盖的限制。运行 `python3 -m py_compile` 和 81 项测试，待 NERSC 试跑核对真实重叠。

- 61466719 已分配四个分片。首格完成六个 NSC 测量分区的行数及对象覆盖核对。新增 `continuous_plots --detailed`，用已有七核心真实汇总渲染时基、独立观测组、双轴零点与误差覆盖率，并目检图。81 项测试通过。等参考回执后继续全区解算。

- 61467286 核验 c_06_07、c_08_00 已有参考提取的归档输入、冻结配置、版本与输出校验和。将两个参考目录绑定到全区清单的原路径，避免重新提取。全区预查已有 19 格输入、16 格参考，正式全区拟合仍待 61466719 的取数依赖。

- 全区汇总增加覆盖审计，按冻结 C 区的 1° 单元检查 91 个处理核心无重叠、无缺格，逐核心记录输入、参考和拟合状态，并核验拟合是否使用本次全区共享图。61466962 在 NERSC 实跑，100 格中 19 格已有输入回执、14 格已有参考回执、全区图尚无拟合回执。试验场结果仍单独保留。61466719 待共享队列资源；下游汇总 61466723 已绑定审计版本。81 项测试通过。

- 61465889/61466589 实测两处接缝扩展并完成两个新增核心，当前 15.971 平方度和 59,095 个 W0；共享参考图三分量降为两分量。东南 Dec−4° 两侧 39／45 颗独立留出星系给出 C0 残差中位差 +34.13／+19.25 mas。61465867 完成两处冻结子区 C1/C1b。重复带 348 对的边界 C0/C1/C1b P68 为 60.62／62.45／60.20 mas，过渡区 62 对为 37.57／50.72／47.65 mas。
- 原生 SQL 四格成功，连同对象 ID 一格新取 17,517,917 条 NSC 测量。共享 CPU 队列重新分配 CPU 导致首次数组的 srun 环境冲突，保留错误并用直接批脚本重提 61466719–61466723。继续检查全区回执及资源，验证完成后汇总。

- v1.2 读完 GPT Pro 连续区审阅，冻结 99.873 平方度 C0 试运行。61465279／61465280 成功提取和汇合参考。61465355 暴露最大连通分量只覆盖重复丰富场，经 61465564 分量求解完成 13.975 平方度和 52,323 个 W0。61465854 汇总观测删组、三路严格同源和整年留出。80 个 Python 测试通过，图及 JSON 已核验。
- 61465194 TAP 超时。61465450 以对象 ID 取得 31,864 个完整归档对象，原生 SQL 探针 83,168 行计数一致。61465641 原生 SQL 四格端到端验证。批量取数 61465770、完备回执 61465843、共同图 61465844、W0 61465845、汇总 61465846。局部 C1/C1b 作业 61465867 与接缝扩展 61465889 分开。检查实际完成、补失败块、同步后续批次。

- v1.1 按 GPT Pro 十项审阅完成。61463655 重放 v1.0 四场 1,353 对接缝，完全复现。61464013 四节点旧场 C1b，61464150 完成独立 south_17 取数子集、Xiao 裁剪和验证。早先 61464103 发现旧缓存缺标准化 field_id，以检测 ID 恢复字段并在独立目录重跑。61464151 四节点保存逐 field 审计，61464352 汇总物理观测块。五场 13.973 平方度，11,222,884 条输入检测，3,344 训练对及 1,438 留出对。原始和逐源留 Scratch，关键小型回执和配对诊断留项目持久目录。
- C1b 五场边界仍高于 C0 21%–50%。三个普通场 148 颗最暗严格 QSO 的 C0/C1/C1b P68 为 14.45/14.07/14.04 mas/yr，保守 2 块。连续 100 平方度暂停，保留 C0。更新 PLAN、PROJECT_CONTEXT、AGENTS、中文报告及两张图。执行 PYTHONPATH=src python3 -m unittest discover -s tests -q（78 项全过），验核公开汇总与 Git 路径白名单。

- v1.0 完成：TAP 长分片停滞，保留全部回执后用预先登记的完整北外侧与东南东半。61462992 两节点完成 5.985 平方度、2,273,281 条标准化检测，413 个暗 QSO 为 12.88→11.25 mas/yr，两独立块。61462965 两节点完成静态亮 Gaia 锚点复核。61462740 实测 549／316 个旧区 SDSS field 重叠，并确认 C3 色项收益区间跨零。61463029 完成东南两块共用 50 个物理组。四处 SDSS 接缝 P68 随 C1 扩大。更新报告、计划、主线、公开汇总与四张图。75 项测试通过。下一步加入实际重叠约束并独立复核，连续 100 平方度暂停。

- v1.0 实测预查 61461736 冻结三区，共 1,243 个 21–23 等光谱位置机会。61461805 复算旧场。稀疏区 1,234 个暗端 C1 退出全部来自 10 mas/yr 形式误差门槛。61461838 的目录服务过慢，保留部分缓存；小块 TAP 归并严格核对 28,582 行，兼容同一档案对象选择，以 61462471 接续三区。72 项测试通过。

- 读取 GPT Pro 对 v0.9 的完整审阅，自 e5aceb3 建立 v1.0 分支。冻结亮 Gaia 规则、额外普通区几何筛选、暗端与块级验收。NERSC SSH 与 v0.9 两区缓存可读。下一步只用覆盖和光谱位置冻结新场，同时核验独立暗星参照。

- v0.9 验收：`61460265` 在两节点 9:45 完成两区。C1 留出星系位置 P68 改善 5.2% 和 7.5%。重复区 164 个最暗严格共同 QSO，NSC／Xiao／C0／C1 径向 P68 9.13／10.63／4.84／4.22 mas/yr。稀疏区 QSO 非劣效未达冻结门槛，连续 99.873 平方度暂缓。更新科学报告、PLAN、PROJECT_CONTEXT、五张图及去标识汇总。70 项本地测试通过。下一步补短基线暗端和实际探测器边界的独立证据。

- v0.9 续跑：`61459551` 用五节点完成全部分片，证实 57 个索引对象在 `meas` 无行。`61459552` 的稀疏计算遇到 `Series` 序列化错误，`703ce82` 显式转成聚合字典并在 `61459854` 完成稀疏复算。重复区原始加权求解较慢，`9f7bae4` 对稀疏矩阵做列缩放，保持目标函数与验收配置。`61460265` 用两个节点各 12 个重采样线程复跑。稀疏区与旧求解的分箱径向 P68 最大差 0.0000018 mas/yr，产出与门槛完全一致。`61459901` 证实两区共享 SDSS run 与 NSC 曝光均为 0。

- v0.9：读取 GPT Pro 最新完整审阅，从 `f71fc8a` 拉出曝光级校准分支，八项门槛写入 `PLAN.md`。`61459003` 完整核验 268,314,513 行 Xiao FITS 和两套光谱母表。`61459025` 三节点预查后冻结连续 C、重复丰富与稀疏试点。`61459164` 四节点复核旧论文 QSO，1″ 内只有一个 Xiao 位置命中的 DR16Q 源为 732,492 个，离原报告差 1,520。`61459320` 五节点取数遇到档案对象无公开测量；补充逐批服务端复查，并保留原缓存续跑。68 项测试及 20 万个 HEALPix/RA 回绕归属检查通过。下一步完成两处同源盲测和零点区间。

- v0.8 四批全部完成。61445708／61445710 完成第四批，61445719 完成 60 区联合评估。107.262 平方度、502,422 W0、473 颗最暗共同 QSO，NSC→W0 P68 23.91→7.32 mas/yr，五个块区间 65–86%。正式门槛 0/60。更新 PLAN、PROJECT_CONTEXT 中文报告与 7 张已核对的汇总图。执行 66 项本地测试、公共摘要校验和出版前文件检查。

- 第三批 61444322／61444377 完成 11 区，21.295 平方度、98,868 W0、63 个最暗共同 QSO，P68 27.52→9.85 mas/yr。第四批 61445708 在四节点运行，61445710 按阶段审核，61445719 在其后合并 60 个核心。

- 第二批 61442153、61442154、61442638、61442644 完成。21.295 平方度、79,205 W0，109 个共同最暗 QSO 的 P68 为 24.84→7.53 mas/yr。对 equator_11 的 1,459 个 M3 组并行自举，成熟批次用缓存化物理曝光集合，审核用时 3:46。第三批 61444322 使用四节点，审核 61444377 等待完成。66 项测试通过。

- 第一批 11 区的每场回执、取数与偏差检查完成，61441307 合并 21.295 平方度、84,101 W0、83 个 22–23 等共同 QSO。二维 P68 25.48→7.60 mas/yr，块区间 59–85%，零点未认证。第二批 61442153 四节点运行，516 个 r 曝光的密集赤道场用 61442154/61442187 取数与拟合。

- 61440625 完成冻结后复核，east_c 的 254 个多波段独有暗端候选中，192 个有留出芯片覆盖，188 个在 1″ 内缺合格的 r 检测，4 个唯一重现。用相同观测条件切片后，最暗两档仍只有两个物理块可比。历史审计、图及汇总已推送 12bda6b。
- 61440556 四节点完成第一批 11 个核心取数（17:52）。10 个已就绪核心转由 61440967 四节点拟合，最后一个重复扫描区由 61441052 拟合。优化 SDSS 读取以处理长尾，NERSC 复读 156 个 FITS field 的 90,310 行并逐列与原先一致，新路由用时 18.6 秒。66 项测试通过。

- 读取「分析项目进展」GPT Pro 对 v0.7 的完整审阅，从 6ed6047 启动 v0.8。四节点预查 61439372 核验 162 个候选，91 个合格。仅用几何回执锁定 44 个核心，四批各约 21.295 平方度。首批取数 61440556 使用四节点并行，正式高精度门槛保持每轴 ±0.5 mas/yr。
- 四节点旧区审计 61439613 完成。507 个严格共同的最暗 QSO 中 140 个保留、360 个形态退出、7 个拟合质量退出，复核了 v0.7 笼统归类的 253 次退出。局部梯度在四区独立 QSO 上未稳定改善。执行 PYTHONPATH=src python3 -m unittest discover -s tests -q 通过 66 项，下一步继续覆盖复核、批次盲验证与跨观测块统计。

- v0.7 的 16 个核心均完成，22.082 平方度、132,045 个 W0。最暗的 140 个盲共同 QSO 的 NSC→W0 P68 为 18.63→6.68 mas/yr，三区块区间 59–83%。没有区域通过完整零点及样本门槛。固定 W1 下 22–23 等多波段 13,631→16,189，整年留出新增候选 5,363/7,058 个具有唯一测试匹配。
- `61420805` 西段长尾场达到 30 分钟，已有检测、关联与曝光元数据用于 `61422255` 续跑，完成耗时 27:05。并发调试分配复用检测查询缓存。合并作业 `61421396` 及多波段观测块区间 `61424609`，保留独立阶段回执。
- `61420998` 细分历史 QSO 退出。89 颗中 62 个因点源形态退出，2 个质量退出，25 个保留。COSMOS `61420724` 完成 0.12 平方度、12 分片、10,895 个档案对象、2,113,412 条测量，首分片跨进程恢复成功。62 项测试通过。

- 读取「分析项目进展」对 v0.6 的完整审阅。从 `42d5271` 分支启动 20–30 平方度区域验证，并冻结 W0 r、W1 r、多波段消融，空间零点、历史 QSO 退出与分片 COSMOS。预查 `61419587/88` 及 `61420197` 锁定 16 个新核心 22.0820 平方度，抽样双覆盖 22.0563 平方度，双覆盖且 NSC r 跨度达标 20.8338 平方度。单块过密范围缩小后重新核验，高纬单扫描保留。
- 共享队列 `61420198/61420517/61420725` 均未开跑，取消本轮未开始任务并迁至 CPU debug 批作业 `61420805/06/07/61420998`。COSMOS 初次暴露缓存方法调用错误，修复后 `61420724` 已验证首分片跨进程续取。
- `61420518` 复核 v0.5 严格的最暗 89 个 QSO。25 个进入 W0 盲共同样本，2 个退出最终质量，62 个退出锚点选择或竞争。`a40697b` 将锚点退出细分为形态、覆盖和竞争，已排队复核。62 项本地测试通过。

- v0.6 四项图、中文报告和六区结果于 `7c7935a` 计算回执完成，Slurm `61417791/92/94/95/96` 全完成。五个普通场 89 颗暗端 QSO 权重更换无稳定收益。相同 W1 权重下多波段保留 2,002→2,532 个 r=22–23 试验解。COSMOS 两分片计数与复读集合一致。保留 W0 普通源基准，下一轮验证新增暗源、批次零点及污染。

- G15 两次先后暴露 DR17 `RERUN` 实际为 FITS 字符串、独立评估入口遗漏 v0.6 阈值配置。修复后 RA 回绕足迹回归和含 QSO、Gaia、g 波段、自由视差的端到端模拟检查通过。最终代码 `7c7935a`，60 项测试通过。已复用可校验的曝光及发布自行查询缓存重新提交 `61417791/92/94/95/96`。

- 读取「分析项目进展」GPT Pro 对 v0.5 的完整审阅。从 `fff92f6` 建立 `experiment-a-v0.6-astrometry`，冻结 W0/W1/W2、异常诊断、自由视差、独立扫描与多波段对照。训练与验证沿用冻结 M3 的独立星系切分，关联保持 1″ 普通源方案。首轮代码 `2044d43`，59 项测试通过。
- 在 NERSC 调度五个缓存试生产场 `61417138–61417142`。位置信息、原数据与必要的曝光元数据留在 NERSC。严格限制本轮范围，不开展大面积取数。


- v0.5 五场 Slurm `61412448/451/452/453`、`61413627` 完成。约 6.04 平方度输出 22,802 个盲目录试验解，2,016 个 r=22–23。COSMOS `61412454` 在 8,000/122,836 个档案对象时因吞吐取消，保留缓存，启用预设的 G09 `61413531/61413627`。
- `61413687` 完成覆盖、零点和资源审计。89 个独立于 Stripe 82 的 22–23 等 QSO，P68 16.15→9.22 mas/yr，盲目录仅 25 个共同控制，零点尚有超标。继续定向 A，暂缓 100–300 平方度及 B。更新中文报告、项目主线、公开汇总及图。55 项测试通过。

- 覆盖预查 `61412060–61412061` 获得五场约 6.04 平方度可用核心。G09 的 SDSS SAS 镜像含空 FITS 扩展，按零行修复；备选暂不计有效面积。冻结 r 探测与宽松档案 r<24（保留 r 测光缺测）取数范围。提交 `61412448/451/452/453/454` 完整核心试生产。本地 55 项测试通过。

- 启动 v0.5，读取 v0.4 最新审阅，冻结六个候选度级核心与普通源质量门槛。按覆盖优先执行代表性场盲关联、M3 与独立暗端复现。

- 三个新场以位置覆盖锁定。共享分区排队较久，收束预查后使用 debug 作业 `61409648`、`61409649`、`61409725` 得到 162 个共同 QSO 和 97 个暗端源。三个核心总面积约 1.29 平方度。
- `61410028` 检查两处 Stripe 82 共享 17 个物理 SDSS run，分别计算对象、场及观测块区间。暗端二维 8.23→3.53 mas/yr，配对收益 57%（43–64%）；北向仍约 −0.67 mas/yr。采用定向扩展 A、暂缓全巡天和 B 的路线。53 项测试通过。更新报告、图、公开汇总和 `PROJECT_CONTEXT.md`。

- `61408894` 四区亮星完成。北天 40、拥挤 96、赤道 47 颗共同 M3。新增分量与二维绝对误差、配对重采样及同源退出数。Pal 5 仍仅能对照 M1/M2。发布两路覆盖预查汇总和亮星图。
- `61408915` 先完成 Stripe 82 东段和北银冠 A，两场有共同位置候选 108，暗端候选 66。先以这两个独立场运行，若有效数不足 50 再按覆盖补场。SDSS CAS 出现分钟级等待，额外验证了 NERSC DR17 SAS 索引及字段，保留备用入口。

- 从 `9eacbec` 建立 `experiment-a-v0.4-nsc`。据「分析项目进展」审阅，将官方 NSC DR2 定为本轮对照，暂停旧目录取数。新增 GitHub 项目主线、冻结 v0.4 设置与亮星/QSO 入口。
- 核验 NERSC 上 DESI DR1 Iron 发布 QSO FITS 可读，冻结八个候选小区。提交亮星 `61408894`、几何/目录覆盖预查 `61408915`。八项 Slurm 阵列超出 debug 提交配额，改为单作业依次预查。
- 用模拟配对与分层抽样核验二维绝对误差、收益区间和覆盖排序，52 项测试通过。下一步用实际覆盖锁定独立取数范围。

## 2026-11-16

### v0.3

- 赤道 Xiao2025 范围切片 `61406739` 终态 FAILED，4/4 所需像素读取超时，未输出切片。完整 FITS 备用入口留在 `legacy_subset`。验证 `PYTHONPATH=src python3 -m unittest discover -s tests -q` 通过 49 项。公布 v0.3 首轮报告、两张图和回执化汇总。后续需 NERSC 可读副本或稳定官方切片服务。

- NERSC `61405053`、`61406300` 完成四区基线和其他三场 M3。固定共同检测时赤道北向偏差 −4.66→−1.33 mas/yr，北天两轴约降至 0.5，拥挤区两轴低于 0.5，Pal 5 无可用校准组。保留各原始运行回执。
- `61405493` 获取赤道 172 个 NSC 曝光、光谱 QSO 和 ScienceDB FITS 首部。`61405956` 色项阶段完成，独立星系跨巡天北向散布扩大，保留 M3；同一 Slurm 作业的旧范围探测失败。精简重试 `61406301` 成功读 4/9 字节区间，256 行中 DESI 202、Gaia 54。
- `61406226`、`61406435` 完成 2016 暗源位置留出和官方 NSC 光谱 QSO 对照。21–23 等 64 条轨迹、163 个测试位置，按对象重采样无稳定绝对误差收益。6 个共同 QSO 的北向绝对误差分位从 M2 5.01 到 M3 1.78，官方 NSC 为 2.99 mas/yr。公开汇总只给极小 QSO 分箱的计数。
- 新增分块范围提取与完整 FITS 本地映射作为地基发表目录的两条路径。对模拟 RING 边界、RA 回绕和 DESI 来源过滤执行最小测试。公开仓库只保存校验汇总、图和说明。剩余项为稳定读取真实地基切片、独立暗星团成员和独立曝光条件复核。

- 读取完整审阅「分析项目进展」，从 `b92912c` 分出 `experiment-a-v0.3-precision`。优先检验赤道场公共偏差与四区冻结精度控制，高自行结果留作 v0.2 证据。
- 新增独立星系零点、曝光与扫描分组、参考对象重采样传播及同检测 M2/M3 汇总。预计降低绝对偏差和绝对误差分位数，保留未参与校准的对象评价。42 项测试通过。
- 原 Xiao2025 Scratch `final_catalog`、`quasar_128` 和 `cluster_128` 目录目前无文件。论文附录核验 `PM_SOURCE` 来源区分，继续寻找成品副本。

### v0.2

- 主挑战 54/54 有完整报告，八次 SDSS 超时全部用原配置重试成功。盲留出 24 颗合格，运动法 19/24，全部 secure，其中 15 颗自行相容。固定半径 0/24、NSC-like 3/24。开发与留出、主与补充、视差切片分开发布。已核对 Slurm 终态、39 项测试、图表、报告链接及公开清单。最终路线为继续 A，先修冲突和零点诊断，暂缓图像级实验 B。

- 开发重复区 `61398724` 的旧缓存重跑完成。242,527 条关联检测，时间 93.0 分钟，峰值约 8.15 GiB。32/32 颗目标存在合格候选，未求解大分量使运动法为 0/32，位置基准为 31/32、32/32。作为计算扩展性证据单列。

- RA 30° 严格多速度注入 `61400077` 核验通过，8 档共 288 次均保留合格运动候选。200–2000 mas/yr 档运动法 secure 96/144，两位置法均 0/144；50 mas/yr 档则低于 NSC-like。用新图和阶段回执替代旧合计口径。

- 主挑战作业 `61397447` 的 33、35、36、37 四项在 SDSS 连接阶段超时。主阵列并发恢复到 3，冻结版本与区域缓存沿用，四项单并发重试为 `61400987`。随后另四项 39–42 也确认连接超时，在 debug 节点以单并发重试为 `61401182`。取数失败仍计状态未知。

- 严格跨巡天高速注入 `61400076` 完成。按逐巡天及历元覆盖核验后，运动法选中 26/26，secure 24/26，两个位置基准仍均为 0/26。用新回执和图恢复这项结论。共享分区正常时，将原主挑战阵列的并发上限从 3 调到 6，原作业和样本保持同一运行回执。

- 发布赤道 2016 年留出和独立赤道、拥挤区四路精度控制。暗源的三法曝光级一致率约 28%，低于独立拥挤区的 47%。赤道全部 SDSS 的北向散布 0.57 mas/yr，但偏差 −4.40 mas/yr；共享误差敏感度未消除偏差。已重绘四区散布与中位残差图。
- 严格注入重跑已提交。北天高速 `61400076`、RA 30° 多速度 `61400077`，从旧作业的同一背景与 SDSS/NSC 几何缓存读入，并行评估同样随机批次。

- 多速度注入 `61396805` 完成后核查指标，发现合计比例可能把完全漏掉 SDSS 的轨迹算成功。撤回两版跨巡天回收结果，保留几何和时间采样计数。增加逐巡天、最早 SDSS、所有时间组及纯度门槛的回归测试。相同模拟批次可并行重跑。

- 核验 1000–2000 mas/yr 补充挑战十个冻结目标。开发、留出各有 3/5、1/5 合格，运动法选中全部，两基准为零。留出 1 颗不够 secure。一处 SDSS 零返回单列，四颗合格目标均属绝对视差 ≥10 mas。发布独立分组图和聚合。

- 赤道区 `61397083_2` 完成，三法为 48/48、48/48、0/48。运动法 48 颗均保留候选，但同一未求解分量阻断选择。三独立区合计输入 199,383 条，选中数 199/200、200/200、55/200。更新覆盖和分阶段图。赤道区整年留出正在运行。

- 独立拥挤区 2015 年留出 `61398194` 核验通过。三法的跨巡天无 Gaia 且 NSC r ≥ 20.5 的一致性命中为 46.8%、46.9%、47.0%。亮 Gaia 样本的曝光级预测均在 99.9% 以上，包含源内重复。本项支持暗源预测的一致性，无法标定误配率。

- 独立拥挤区 `61397083_3` 完成。三法选中 96/97、97/97、0/97。97 颗均过候选生成、筛选和合并，均因大型分量无可行解退出；整年留出已运行。高自行补充作业 `61397705_6` 标准化时遇到真实零行 SDSS 返回和空表时间类型错误，取数回执完成。修复空表数值类型，增加零行校验并单列覆盖退出，38 项测试通过。

- 按冻结的 10 mas 绝对视差阈值加入高自行挑战切片，只读取各场经校验的 Gaia 验证输入并发布队列级计数。36 项本地测试通过。主、补充阵列已分别达到 3、2 个并发作业。

- Pal 5 冻结竞争审计 `61398951` 完成。三颗漏检均被多条带同一目标标签的轨迹阻挡，最佳单候选替换的总分下降约 94–774。这批证据支持目标函数偏好碎片化。核对高自行两阵列已有首个完成报告，其余持续运行。

- 为 Pal 5 的三颗选中阶段漏检加入冻结分量的竞争审计。比较正确候选分数与全部共享检测的已选轨迹总分，核对竞争轨迹是否带不同 Gaia 标签。35 项测试通过，待用同一份候选和分量运行。

- 开发重复区的 debug 重试 `61397512` 取数、标准化和清单完成，在关联阶段达到 29 分钟上限。核对独立区的资源格式后，以相同配置和缓存提交共享 CPU 的 2 小时 30 分钟作业 `61398724`，未重复下载。高自行主阵列的第一项已开始运行。

- 独立北天 A2 `61398360` 完成，50 颗同源，5 颗 NSC 时间基线不足。加入一次 SDSS 的东、北向配对散布区间均小于零，仍留有分量偏差。两个 SDSS run 的共同覆盖只有 2 颗，因此该区主要验证了长基线的收益。汇总与图已核验。

- 校验 Pal 5 重采样作业 `61398280`，四路原始汇总指标相同。早 SDSS 的北向 NMAD 改变量为 −1.52 mas/yr，样本内 95% 区间 [−3.17, −0.11]，全部 SDSS 相对一次 SDSS 未分辨出散布差异。独立北天 A2 `61398360` 已开始。重绘面积、年份和独立夜数覆盖图。

- 为 Pal 5 的同源东、北残差散布加入配对重采样，检验一次早 SDSS 和全部 SDSS 的差异能否与样本波动区分。样本内区间不包含跨曝光系统误差。34 项测试通过。拥挤独立区完成关联后将运行整年留出 `61398194`。

- 修正后 RA 30° 整年留出 `61397819` 通过。Gaia 源的跨巡天留出分别正确命中 122/122、125/125、125/125 次，来自不同方法的 1、2、2 颗源。无 Gaia 的较亮 r 切片三法均 402/1047 次一致，缺独立真值。独立北天 `61397083_1` 三法均恢复 55/55，NSC 只有两年，无法检验整年内插。补全汇总、留出图及挑战队列脱敏汇总，33 项测试通过。

- 冻结 `5de4372`，建立 `experiment-a-v0.2` 和独立 Scratch 目录。读完 GPT Pro 审阅，按八步推进。旧挑战 `61394719` 仍为 `PartitionDown`。四个 v0.1 缓存存在。
- 修改关联分量处理、曝光背景估计、近重复与候选评分，加入不可变阶段记录和带 SDSS/观测季约束的恢复流程。目标是减少计算覆盖损失、拆分和标签丰富引起的乐观偏差；用边界回归和四区旧缓存检验。
- 四个回归案例在旧实现均失败，修复后 `PYTHONPATH=src python3 -m unittest discover -s tests -v` 通过 15 项。真实区指标等待 Slurm 计算。
- 独立实现 A2 同源四路比较，增加按 run/camcol 的留出残差、逐 run 自行改变量，以及 GLS 共享误差敏感度。新增 GLS 测试与显式稠密协方差求解一致，累计 16 项通过。

- 修复整年留出和多方向负对照。冻结新代表区、独立高自行开发/留出、近距真值年视差和 NSC r 波段暗源切片。真实背景注入采用 NSC 芯片和 SDSS 扫描几何及动态缓冲；数据尚未扩区。
- 运行 `python3 -m compileall -q src tests`、`PYTHONPATH=src python3 -m unittest discover -s tests -q`，22 项通过，含盲关联、生成拟合及后置 Gaia 恢复流程。
- 核对 `sacct`、`squeue` 和 `sinfo`。普通 CPU、共享分区均 down。合并本轮四个待跑小作业，保留四区回归 `61395302` 和独立 A2 `61395303`；旧挑战 `61394719` 未重复提交。下一步在输出出现时核对阶段和真实统计。

- 再次用 `sacct`、`squeue` 与 `sinfo` 核对三个活跃作业和分区。仍为 `PartitionDown`，各作业无开始时间及汇总产物，沿用现有作业号。
- 增加 v0.2 聚合导出及运行回执，核验冻结配置、已完成阶段、产物与跨阶段校验和。复现并修复后续阶段读取已改变原表的缺口。按队列和自行档汇总，阻止不同配置混入同一队列。29 项本地测试、语法检查通过。

- 第三轮用 `sacct`、`squeue --start`、`sinfo` 与 `scontrol` 核查。三个原作业仍为 `PENDING (PartitionDown)`，没有已知开始时间或汇总。普通 CPU、共享 CPU 与 GPU 作业分区均为 down。核对可见的 up 分区及当前账号 QoS，没有已获授权的替代分区。保留原作业，实际验证等待调度条件改变。

- Perlmutter 分区恢复。原作业开始运行，先取回通过校验的 smoke 回归汇总。运动关联选中并标为 secure 2/2，Gaia 自行相容 1/2。已选跨巡天对象中仍有 14 个真值不完整，不能用这一小区认证污染率。
- 为真实足迹注入冻结独立控制目录和增宽背景的北天高速场。SDSS 几何文件纳入阶段校验，逐区覆盖配置在留出阶段生效。29 项测试通过。

- 四区回归 `61395302`、A2 `61395303` 和原挑战 `61394719` 完成。通过导出回执核验四区与四套固定同源对照，生成阶段图及 Pal 5 精度、run 留出图。运动法选中 22/25、secure 18/25、自行相容的 secure 16/25；三颗漏选均在最优 Pal 5 分量内。原挑战只有 1 颗 200–500 mas/yr 验证星，三法均漏检。
- Pal 5 固定同源的已发布 NSC、NSC 重拟合、一次早 SDSS、全 SDSS 北向 NMAD 分别为 2.73、2.37、0.85、1.34 mas/yr。共享误差处理仅部分改善全 SDSS 散布且不消除北向偏差。程序新增严格同对象的端到端与固定关联比较。
- 代表区阵列 `61397083` 和挑战设计 `61397196` 排除已读的回归旧区；留出和平移、真实注入注册至 `61396805`。真实高速首次 `61396806` 为 SDSS 连接超时，沿用配置和缓存重试为 `61397326`。31 项本地测试通过。

- 真实北天高速注入重试完成。10,000 mas/yr 的 36 次注入中，26 次具有合格时间覆盖，运动法选中 26 次、secure 24 次。第一轮整年留出和多方向平移结果已核验。加入误差门与竞争分解，并给无 Gaia 预测加芯片覆盖；缓存 RA 30° 重诊断及独立场留出已提交。
- Pal 5 同样本重比较完成，secure 子样本的盲关联与 Gaia 固定关联具有相同的稳健散布。原挑战冻结 54 颗（`61397447`）；从更宽的独立搜索域另冻结 1000–2000 mas/yr 的 10 颗（`61397705`），单独保留分母。独立开发区遇 SDSS 连接超时后在同一缓存重试。

- 首轮 RA 30° 的 125 个 Gaia 留出匹配全部异常失败，但真实残差中位数仅 23 mas。复现并修复了把曝光内 KD 树索引直接用于全表的问题。`test_counterfactual.py` 在旧实现失败，修复后 32 项通过。受影响的旧聚合标为无效，保留上游关联、注入和 A2。重新运行 RA 30° 与独立场整年留出。

### v0.1

- **实验目的** 验证是否能用真实 SDSS+NSC 单曝光目录改善无先验自行关联，并分离 SDSS 首次早测量与重复观测的收益。
- **环境与数据** 核实 NERSC SSH、HOME 与 Scratch 写权限、配额及 Slurm 账户。HOME 13.15/40 GiB、Scratch 4.56/20 TiB。参照现有 Slurm 项目和实际账户信息使用 CPU debug。旧项目只读，找到产物目录但未找到源码。
- **操作与文件** `deep_pm` 的 fetch、normalize、inventory、associate、fit、validate、report 在 Slurm 上运行。SAS/CAS 字段抽样一致。SDSS 使用 bit 0 运行内去重。NSC 备用 SQL 接口成功，逐曝光抽样和对象索引在八个曝光取得同一批 134 条测量。
- **运行与修复** 早期序列化因 NumPy 布尔值中断，修复后在同一冻结输入重跑。Pal 5 分块达到显式行数上限后拆分并从校验缓存续跑。关键核验见报告与汇总。
- **验证** 本地和 NERSC 均通过九个单元测试。四区共 57,723 条共同关联检测和 25 颗 Gaia 核心验证源。竞争分量超限造成运动法漏检。只在开发区提高上限后恢复 2/2。北天真实全种子搜索与稀疏种子均恢复 2/2。
- **待跑检查** 已将单独 Gaia 高自行挑战提交到 Slurm。普通 CPU 与共享分区显示 down，保留排队中的作业，挑战结果未纳入 v0.1。
- **决定** 报告保留原始独立结果和平移负对照。下一阶段在实验 A 解决拥挤冲突、采样覆盖及污染率，暂缓实验 B。
