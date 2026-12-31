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
