## 2026-12-13 · v2.13 experiment only

[实验报告](reports/experiment_A_v2.13_stellar_calibration.md) · [方法](docs/method_v213.md) · [参数和结果](reports/v213_science_tables.md)。[v2.12 J](docs/method_v212.md) 继续作为唯一签发目录。v2.13 是 137 块局部固定成员实验，不是可查询的新星表。保留三架对照和逐带支持，禁止把本次已读出的验证源当作新确认样本。新原生色项可覆盖真实缺色源，但不能在暗星外部零点或覆盖证据不足时批量替换 J。仅在作者另行决定后考虑更新；不改论文。

## 2026-12-13 · v2.12 active

Use the [single signed J master](docs/method_v212.md), [release](results/summary/v212_release.json), [report](reports/experiment_A_v2.12_unified_calibration.md) and [figures](reports/v212_figure_facts.md). These supersede all historical current-entry instructions below. Preserve C0 and existing membership, calibration and motion files as dependencies. No fitting on the disclosed confirmation sample. Extra APO r DCR stays zero. Keep original and updated geometry distinct. Use actual dual-survey, common-area, joint multi-epoch fits for the primary Xiao comparison. Never treat a finite short-arc motion as evidence of reliability or a conditional external slope as a PM scale. Leave paper text to the author and ChatGPT.

## 2026-12-13 · v2.11 current

Use the [single signed C0 master](docs/final_method_v211.md). Keep the [locked grz test](docs/protocol_v211.md) distinct from production. Do not tune on the disclosed confirmation sample. Xiao comparisons require main_sky, fitted_sdss and fitted_nsc, with joint_multi_epoch primary. Use original density resolution and recompute trends in doubled bins. See [figure facts](reports/v211_figure_facts.md).

## 2026-12-13 · v2.10 current

Use [one signed catalogue](docs/closure_method_v210.md) with C0 and inherited motion amendments. Preserve the [v2.10 test](reports/experiment_A_v2.10_chromatic_closure.md), prior decision and dependencies. Use observed source r for main comparisons and spectral r for confirmation. Keep scan coverage separate from actual membership and fitted mode. Reference [figure definitions](reports/v210_figure_facts.md) for updated plots. Leave manuscript revisions to the author and ChatGPT.

## 2026-12-13 · v2.9 complete

Use the [signed v2.9 entry](docs/chromatic_release_v29.md) and [scientific readout](reports/experiment_A_v2.9_chromatic.md). Retain C0 and the merged motion amendments. Earlier task headings are historical. Preserve all private dependencies and keep manuscript editing separate.

## Active priority 2026-12-12 · production C0 chromatic calibration

User [integrated task](docs/chromatic_calibration_20261212.md) supersedes the earlier freeze on chromatic calibration and all older priority headings. Keep accepted references, master selection and adopted motion identities. Complete paired selection and independent evaluation before any global update or expanded motion controls. Preserve the paper draft unchanged.

# 科研与执行约束

科学问题 → 可检验假设 → 最小真实数据实验 → 结果判断 → 调整研究路线。每项改动说明瓶颈、指标、验收和无效时停止/调整；保存正负结果、失败回执、参数、版本与决定。代码跑通/源变多本身不是科学进展。

## Current priorities — v2.8 publication completion, 12 December 2026

The completed science anchor is **f4aaecac9132249feac98791d3d1bb8593521cc4** on **experiment-a-v2.7-unified-main**. Execute [the current task](docs/current_task.md) and [the complete publication-completion prompt](docs/next_stage_v28_publication.md). The [scientific review](reports/review_v28_20261212.md), [method/sample inventory](docs/current_method_and_samples.md) and [first manuscript draft](paper/manuscript.md) describe the current state. This section supersedes historical priorities, HPM pauses, missing-DCR tasks and obsolete resource ceilings below.

- Preserve the sole morphology-neutral master and the accepted galaxy reference selection. The adopted calibration is quality-repaired C0. The main release contains 902,927,408 rows and 518,650,953 finite PMs, including 254,942 adopted motion amendments with aliases and physical membership.
- The DCR endpoint is complete. It gives positive conditional QSO evidence, with a faint-bin north-zero upper bound +0.273 mas/yr exceeding the registered +0.10 limit. The trial uses its recorded earlier reference. The separate SDSS r zenith-magnitude model lacks independent positional support. Keep these exact scopes; no new global colour/DCR/magnitude calibration in the current stage.
- Complete one fixed, prospectively registered negative-control expansion for the frozen 300–1,000 mas/yr candidate question, subject to the existing 1% gate and measured cost. Replace hard-coded control sampling weights with actual inclusion probabilities. Preserve input-to-fitted-speed migrations and unchanged source/reference fits. Integrate any supported amendments through the same master.
- Clarify searchable versus native-fit-eligible motion opportunities and unique-target recovery limits. Rejoin retained HLC/GPS1+ uncertainties and quality/mode information; separate positional recovery, fixed-vector tolerance and uncertainty-aware residuals.
- Correct the survey-dependent residual morphology label. Recompute affected small diagnostic aggregates only where grouping changes. Finalize publication figures and schema from the adopted master; use real observed support for the main baseline map.
- The last ledger records 8.161351996527777 of 24 approved regular stage node-hours, leaving about 15.838648. Reconcile live billing. Use the remaining approved regular allowance for the complete bounded stage and delivery. The separate 24-hour conditional calibration allowance has zero use and remains conditional; it is not general spare budget.
- The user authorizes verified obsolete-output cleanup for this project. The latest ledger records 919.45 GiB reclaimed. Protect the actual dependency closure: source Parquets, current amendments/aliases, adopted reference/draws, physical members, retained validation/control evidence and unique inputs. Active dependencies can live in old version directories.
- **The assistant writes and revises paper/manuscript.md, scientific narrative, references and final captions. Codex supplies data processing, factual tables, validation and scientific figures. Codex must not write or revise manuscript prose.** Deliver one factual change manifest for the assistant.
- Keep the accepted galaxy selection; the Pal 5 colour–colour purification route is closed. Gaia DR4, new external-catalogue acquisition, full PSF/pixel remeasurement and an open-ended association redesign remain outside this bounded stage.
- Real science stays on NERSC Slurm. Public material consists of approved code, documentation, aggregate results and figures. Preserve private rows and detections on NERSC. Work through the complete stage; avoid repeated small research loops and sparse process-report plots.

## Current scientific release

Use the [v2.8 science report](reports/experiment_A_v2.8_calibration_and_motion.md), [same-master tables](reports/v28_same_master_science_tables.md), [release receipt](results/summary/v28_release.json) and [single-master entry point](docs/motion_acceptance_v28.md). The v2.7 parent/reference remain active dependencies of this release. Historical sections below record their original stage instructions.

## Historical execution constraints: 2026-12-10 v2.7 review

The user accepts the existing reference-galaxy selection. Keep it and close the Pal 5 colour–colour filtering branch. Verified native bad-measurement removal is the separate data-quality repair. This section and [the current task](docs/current_task.md) supersede conflicting historical colour-purification, trial-only stopping and old-budget statements below.

- Deliver one morphology-neutral master, one physical-source identity/owner and one adopted PM per resolved source. Known observed r<23.5 and unknown-r statuses use one frozen policy. Large valid position errors propagate; morphology, proximity, time support, fit quality and calibration role remain columns.
- Source photometry must distinguish genuine absence from exclusion of astrometric measurements. Reuse cached quality-valid photometry with established physical identity. Preserve all boundary/conflict/rank-failure ledgers and wire dependency signatures into actual checkpoints.
- Scientific baseline remains v2.6 / 7db7a8f; the reviewed v2.7 head is a2d030b4c6643c80c374a5aa879752f934f4db20. v2.7 completed calibration decisions and trials, while unified full-footprint production is the next deliverable.
- Resolve the remaining SDSS-r residual DCR question in one prospective representative experiment with supported DECam g/r terms. Preserve the v2.7 registered decision. Follow the current task's fixed operational endpoints, fresh validation and <=1.0 additional billed node-hour cap for this experiment. If inconclusive, select the quality-corrected base and continue production inside the same stage.
- Update affected complete reference components and their synchronized errors consistently, then perform one adopted-model source update and global identity closure. Reuse successful small components and unchanged inputs when signatures agree.
- From the same final master deliver whole-footprint held-galaxy/QSO maps, strict Xiao2025/NSC comparison, HLC/GPS1+ faint recovery and errors, a mode-complete variance budget, existing high-motion integration status and the paper figure set. Main reporting includes real support at r=23–23.5 and unknown r.
- Keep Gaia DR4, PSF/pixel work and new all-footprint high-motion discovery paused. Reuse existing validation catalogues. Real science remains NERSC Slurm; public artifacts remain approved aggregates/code/docs/figures.
- Authorized cumulative ceiling is 45.75 billed CPU node-hours as of 2026-12-11, including the approved 3.75-hour extension for disjoint final recovery. Reserve at least 2 hours for delivery and reconcile live parent billing. The earlier +7-hour proposal has no authorization. Measure complete remaining cost from retained real production partitions; any necessary extension request states the priced deliverable and completed reusable work.
- Routine implementation and intermediate diagnostics continue autonomously through the complete stage. Final output is the one usable catalogue and scientific evaluation, or a concrete priced resource/access blocker.

[Scientific review](reports/review_v27_20261210.md) · [Complete prompt](docs/next_stage_20261210_production.md) · [Paper style](docs/paper_figure_style.md)

## 存储、执行和记忆

- 真实科学计算全部NERSC Slurm；个人PScratch为工作根，原始/逐检测/逐源/像素/参考/私人验证不进本地或GitHub，不追加Home备份或HPSS前置。
- 本地和公开仓库只允许代码、科研文档、审核去标识聚合和图。真实绝对路径写不提交配置；同步明确允许列表。
- 新会话先git状态/分支/fetch/历史，再WORKLOG和PLAN；阶段后更新PROJECT_CONTEXT、PLAN、WORKLOG和有意义git提交。WORKLOG逆时间，历史保留。
- 其他项目与唯一输入保留；本项目旧产物按上方2026-12-12用户授权和真实依赖清理。恢复以真实输入/实现/参考/支持/规则SHA为键，已成功阶段不重跑。worker受实际CPU/RSS约束，数值库单线程，step不重复计费。

## 数学与数据约定

- v2.2历史方法基线0320f59、2751.446deg²/2875核心/15858226科研解；v2.4全域科学快照见下。SDSS每真实物理run发布r；NSC全部合格单曝光band，无固定band白名单。原0.8形态保留为v2.4推荐样本历史定义；新全源母表与自由PM发布不以此阈值作为入选条件。
- 原生东/北误差与50mas只合成一次，前向Jacobian完整2×2/GLS/Mahalanobis；所有角门槛球面。J2015.5标准ICRS完整4×4含位置—速度导数，不凭QSO指标退回错误度量。
- 参考按完整物理连通图联合求解SDSS run/camcol与NSC exposure；SE前NSC中位gauge、unfiltered及48同步对象draw。新主表对已有可解参考传播实际SE，native12mas保留为历史支持标签。各核心共享同一物理图和公共模式。
- 条件误差、绝对零点、源身份/盲选择和实际机会分母分别评价。NSC r≥21 Gaia PM退出精度排名/模型选择；亮Gaia仅亮端一致性与颜色转移控制，保留共享参考系依赖。不同源r/光谱r、origin控制/最终owner各自记账。
- 不把已知位置控制替代盲目录，不按验证残差挑样本或训练系数；原/新质量退出保留。NSC已用Gaia标定，绝对独立性限制须说明。

## 已完成的 v2.4 范围

科学快照54c9ce5286b8b74797cf1bcc69c8b177fbcb0f26（2026-12-03）已完成18,110来源块、Stripe82和六组科学图，最终85,860,706源，产出支持面积12,411.59deg²。原阶段预算48计费CPU节点小时，实际38.557含失败/取消。科学数值与定义见[全域报告](reports/experiment_A_v2.4_full_footprint.md)。

## 2026-12-10 早一轮任务（历史）：唯一主样本与颜色校准定案

科学审阅基线为 v2.6 的 7db7a8f216ec17397c4c6a791f8694bfd71ba4ba。已完成全部18,110来源和492,746,434个有限解；共同12,411.9733deg²掩膜内412,111,789个。当前生产采用C0/M0，跨仪器残余DCR已在984来源验证。完整审阅见[科学审阅](reports/review_20261210.md)，执行以[本轮完整任务](docs/next_stage_20261210.md)为准。以下要求优先于所有历史样本/发布安排。

- 用户只要一套源级主样本、一张物理源主表、每源一个采用解。参考/色项子集实验与旧快照用于复现；正式入口统一。mode、形态、误差、时基、参考角色、颜色支持及近邻状态作为列，科学图共用母样本并分层。
- 主目标只按明显坏flag、合理源级星等及可计算性选取；默认观测r<23.5并固定来源。形态不限，大位置误差进入拟合传播，PM误差/残差/短时基/近邻/参考SE作为质量信息。r缺测保留状态与可得PM；时间不足者保留一行和空PM原因。
- 200mas单历元精度、12mas参考SE与历史long_joint限制分别按新策略处理。已有可解参考传播真实不确定度；纯位置近邻和共享检测/身份冲突区分。新增测量允许并入旧M0物理源，旧claims仅作历史证据。
- 只有校准参考星系采用严格测光/天测、形态、去混叠及颜色纯度规则。补齐参考链的可核实坏flag条件；以独立Gaia/光谱类别测污染，按固定物理身份留出。主表保留训练参考身份，独立验证按角色排除。
- Pal5关系(g−z)0=1.7(g−r)0−0.17、0.10mag作为恒星轨迹初值；明确原生测光系统、颜色误差协方差和适用色域。去消光色服务分类，观测色服务DCR。颜色筛选的密度/连通性/色域代价与PM收益配对评价。
- DCR按真实高度角/天顶方向与仪器×波段建模；SDSS r已有上游DCR，本轮处理发布残差。现有DECam g/r/VR的正证据及APO/r过校正、北天组合退化一并使用，按支持域合成一个最终模型。
- 复用原始缓存、身份、真实时间和几何。目标规则变化只更新受影响成员；参考改变重解受影响完整连通分量及同步协方差。核对draw中心化、训练成员自包含相关及完整本地夜定义，与一次配对实验一起完成。
- target_selection_policy及真实依赖SHA进入checkpoint。不变成员/参考/模型复用。一个完整阶段内完成选择、参考纯度×DCR子集取舍、最多一次必要全域更新和最终科学读出。
- 现有Matterhorn、HLC、GPS1+与全域星系全部复用。Gaia DR4、全量PSF/像素重测继续暂停。DR3限亮端/颜色/HPM辅助，记录NSC上游Gaia DR2依赖。
- 已批准40计费CPU节点小时的v2.6实际用量19.308，名义余量20.692；按实时父分配账本校正，预留至少2用于最终交付。不默认新增额度。
- 论文图遵循[长期规范](docs/paper_figure_style.md)，从统一主表给出真实分布、全域零点/散布、暗端恢复与颜色机制；少量计数/状态/系数用表。

## 2026-12-09 历史任务与用户要求

当前审阅科学提交为1171b9666b015b872d4e74bff92db23211e040fe（v2.5），完整下一阶段任务见[颜色、暗端完整性与全域认证](docs/next_stage_20261209.md)。以下要求优先于历史阶段安排：

- 主线是r=21–23的完整性、身份可靠性、残余颜色/空间零点与误差校准。一次完成完整科学阶段，集中交付用户逐项问题的答案和论文图。
- Gaia DR4暂停；Gaia DR3用于亮端一致性/颜色响应及高自行辅助验证，说明NSC上游Gaia DR2参考依赖。主目标PM由地面位置自由拟合。校准身份与评价身份分开。
- 暗端外部比较由S82扩展到可取得的GPS1+、广域deepPM及HSC–S82/COSMOS等成品，先核真实交集、来源和共享测量。PSF/像素重测留在当前任务范围外。
- 全域独立留出星系需覆盖整个有效足迹和各参考分量，交付两轴median及两轴NMAD图。训练星系标记calibration_role；科学零点验证采用留出身份。
- 现有DECam g局部M1保留为负结果；下一候选优先检验SDSS r残余色项及有支持的NSC仪器/波段，按物理几何、真实时间杠杆与配对区间决定采用。SDSS DR9+已有DCR校正，新增模型处理发布坐标的残差。
- 全源发布保留形态中性的有限解和质量，明确联合/NSC-only/SDSS-only/无解来源及状态。按物理身份处理不同SDSS run和NSC别名。允许开展有界高自行补救及冻结验证；v2.3高自行限制属于已结束阶段。
- 审阅发现增量morphology混合SDSS TYPE和NSC CLASS_STAR；time_rank混入SDSS-only政策退出。修正元数据语义及派生统计，复用已有PM。
- 当前生产为v2.4 M0的85,860,706源；v2.5新增S82恢复证据覆盖八核心。QSO现有DR16Q/DESI档案1,964,261行，本目录匹配1,129,077，严格共有631,765；各图使用对应科学分母。
- 新任务的预算方案在任务书单列；实际计算遵守用户已确认资源。原阶段计费记录保留，成功分片复用。

## 2026-12-08 历史任务安排

- 全源发布以形态中性的唯一物理源母表为分母；有限PM解、协方差、观测支持和质量标记一并保留，推荐科学样本单列。各输入和拟合来源明确标记，低信息或身份不明者保留状态。
- 优先闭合暗恒星完整性与残余零点；颜色/DCR、星等和空间项以有物理预测的留出对照决定。保留v2.4为固定比较基线。
- 此阶段初始安排为S82主验证与Gaia DR4互补性；当前范围按上方2026-12-09要求执行。
- 所有主要科学图长期遵循[论文绘图规范](docs/paper_figure_style.md)，直接参考Xiao2025实际原图。统一RA270°居中、白底彩色小圆点、紫色银河面、横色条及原论文密度图结构。状态/计费/几个总数用表格或文字表达。
- 下一阶段整体验证和发布任务见[2026-12-08交接](docs/next_stage_20261208.md)。复用已完成产物、集中交付科学结论和论文图；全量PSF图像重测独立立项。

## 已结束的 v2.3 授权范围

- 按[八步预登记](docs/faint_star_protocol_v23.md)完成HACKS暗恒星验证、冻结误差来源及40对象早期像素信息试验；40通过才继续415中共享已验收条件子集。总4计费CPU节点小时含失败，达到上限停止新派发并交付真实完成/剩余。
- HST相对PM与Gaia定锚绝对转移分列，零点公共误差不除sqrtN；HST仅外部身份/验证，不改主目录。
- 新像素位置/PM自由，晚NSC只进入一次，旧SDSS目标质心不再作独立似然；独立同场校准/正控/同深度移动注入/留完整run/空位置/初始化稳定性均需记录。
- g分支9a7d7db与形态0.6已收束，不再搜系数/阈值或自动采用；本轮不扩天空、不重解全域、不做全量PSF、高自行或论文正文。

历史说明保存在[阶段指令快照](docs/agent_history_through_v22.md)及各版科学报告，当前用户指令优先。

- v2.3有限验收已收束：[结果](reports/experiment_A_v2.3_faint_star.md)。条件信息通过不能越过独立框架/偏差/覆盖门槛；未经新任务不得自动扩415或将本轮拟合写回生产目录。
