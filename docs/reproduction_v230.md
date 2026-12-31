# v2.30 数值复核

在研究分支已交付的提交根目录，Python 3.10+，NumPy、pandas。命令只读。清单程序还校验冻结旧输入。
```bash
d=results/plot_data/v230
s=scripts/v230
python3 -B "$s/manifest.py" .
python3 -B "$s/kit/check_v230.py" . --sky "$d/sky"
python3 -B "$s/audit_sky.py" "$d"
```

从公开表重新计算逐格提升时，指定一个不存在的新文件。
```bash
work=$(mktemp -d)
python3 -B "$s/kit/sky/build_gain.py" "$d/sky/pair/paired_sky32_pm.csv.gz" "$work/gain.csv.gz"
cmp "$work/gain.csv.gz" "$d/sky/paired_gain32.csv.gz"
```
压缩库版本不同可解压后比较数值。区域统计另需 healpy 与 SciPy，先将 sky 复制到临时版本目录，运行 python3 -B scripts/v230/sky_stats.py . 临时版本目录。读入的面积表采用共同多历元机会掩膜，区别于仅覆盖两端的 opportunity。旧输入由 manifest.known_inputs 固定。

授权环境下，使用独立 Slurm CPU 工作区，脚本目录为工作目录，b 为只读数据根，v 是本轮私人输出根，frozen 按仓库相对路径放置已校验旧表与 v228_pairs.py。预建 v/raw、v/public/sky。依次运行 python -Bu sky_run.py pair、qso、galaxy，按上例计算 paired_gain32，再以独立进程运行 spot.py。原仓库读取器、角色和冻结文件均须匹配。已通过时直接验签复用。并发读取分区仍逐件校验签发哈希，保留独立列投影供复验。私人数据不随本包分发。

## 完整交付

只读复验命令为 `bash scripts/v230/public_check.sh`。清单固定旧提交的 24 件依赖及所有本次科学文件。全量克隆时这些都在原位。稀疏克隆时，先取 scripts/v230、results/plot_data/v230、reports/v230*.md、docs/*v230.md，再按 manifest.json 的 known_inputs.path 取旧输入。包内程序按原字节保留，包括部分末尾空行。无需远程账户、图像文件或绘图依赖。独立 SQL 验证和原始影像表回读只在 NERSC 执行。

### 归档环境恢复

- 仅在获准的 Slurm 分配内运行计算。使用新的私有目录和获准环境，按原样放置随包正文与 SHA256SUMS，核对 design_v230.json 的摘要，准备 lock.sha256。保留既有 b 下 v2.23 至 v2.29 的实际读取链，尤其 v228_pairs、v228_stars、groups、fields 和签发读取器。old 目录需要 v2.29 的 04_clusters_gates、04_clusters_motion、04_clusters_profile、06_field_errors、06_training 这五份文件。仓库脚本不会提供任何账户、凭据或私人路径。先核对实际资源、完整签名和已有回执。
- worker.sh 是现场环境入口，queue.sh 管理同一分配内独立步骤。submit.py 记录本轮会计口径，绑定本轮时间和限额，不能用于申请新阶段的资源。本轮阶段均已结束，恢复验证只读取现有回执。pilot 通过后，primary 生成两份 QSO 表与场均、冻结星团成员和追踪小样。bulk 使用 9 线程上限读星系，6 个进程追踪其余来源块，同时对照星团、几何和冷启动。sky_run 缓存的投影仅在私有目录使用。
- 验证链为 checkstage 的 spot、trace_native、trace_check、clusters_leave、clusters_dd 与 yields。后续 xcheck 和 verify_raw 核验原 X 和未分类身份，前者只访问冻结的 1731 个方向，V3 顺扫一次筛出近邻，后续只读签名稀疏缓存。SQL 将两档达标条件从分量平方重新建立。簿记命令与清理分开，公开恢复流程不执行删除。失败的中间程序按私有 sources 哈希留档，公开代码是修复版本。无需再执行失败单或重复有效步骤。
- 归档自检 cold.sh 使用隔离解释器和受保护持久归档，禁读原 PScratch 输入。星团组计算使用原 48 份同步响应。同一参考网内先按净权重合并，其他模型不重训。字段所列运行条件和小数保留口径见各目录 JSON。trace_handoff.py 的可选历史函数核验须完整 Git 历史，仅核验交付表无需此操作。重新统计只写入新的试验目录。
- 技术纠错保留三项。64275628 的可空布尔扫描掩膜使 NumPy 误用 object 索引，显式转布尔后只补同人删组。64275771 将非连续的增量光谱键当行号，改为按 q 对齐并逐值核位置。64275861 完成了 V3 投影和星系临时分片回收，随后 SQL 和 pandas 的索引位宽不同导致断言退出，统一整数宽度后复算。另将原表 Gaia 大小写标签统一后只复读稀疏缓存，验证 29 条替代候选。没有更换样本、阈值或参考框架。
