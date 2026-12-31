set -e
source queue.sh
mkdir -p frozen/results/plot_data/v229
cp -n old/04_clusters_{gates,motion}.csv frozen/results/plot_data/v229/
run galaxy bash -ec 'python -Bu sky_run.py galaxy;python -Bu kit/check_v230.py frozen --sky "$v/public/sky"'
run trace python -Bu trace230.py --workers 6
run geom python -Bu trace_geom.py
run clusters bash -ec 'python -Bu clusters.py;python -Bu clusters_check.py'
run cold bash cold.sh
finish
python -Bu trace_stats.py > "$v/tstats-$SLURM_JOB_ID.txt" 2>&1
