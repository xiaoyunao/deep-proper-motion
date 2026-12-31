set -uo pipefail
pids=()
run() {
 local program=$1
 shift
 /usr/bin/time -f '%e s RSS %M KiB' "$@" > "$v/$program-$SLURM_JOB_ID.txt" 2>&1 &
 pids+=($!)
}
finish(){
 local rc=0
 for p in "${pids[@]}";do wait "$p" || rc=1;done
 pids=()
 return "$rc"
}
