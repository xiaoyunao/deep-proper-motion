set -uo pipefail
python -Bu check_v229.py frozen > "$v/baseline.txt" || exit 1
pids=()
for i in inventory groups_alt fields_extract;do
 /usr/bin/time -f '%e s RSS %M KiB' python -Bu "$i.py" >"$v/$i-$SLURM_JOB_ID.txt" 2>&1 &
 pids+=($!)
done
rc=0;for p in "${pids[@]}";do wait "$p" || rc=1;done;exit "$rc"
