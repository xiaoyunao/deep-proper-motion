#!/bin/bash
set -euo pipefail
umask 077
b="$PSCRATCH/deep-proper-motion"
root=$b/v2.27
cd "$1"; shift
cp scripts/v226-init.py src/deep_pm/__init__.py
if [[ -n "${DPM_INTERACTIVE:-}" ]];then
  echo "$SLURM_JOB_ID $DPM_ACCOUNT interactive $DPM_INTERACTIVE $*" >> "$root/private_jobs.txt"
fi
exec > "$root/$SLURM_JOB_ID.log" 2>&1
export PYTHONPATH="$PWD/src:$b/v2.26/run/src:$b/v2.25/run/src:$b/v2.24/run/src:$b/v2.23/run/src:$b/v2.4/code:$b/v2.2/runtime:$b/v2.3/release-85e7040/src:$HOME/projects/deep-proper-motion/.runtime"
export PYTHONDONTWRITEBYTECODE=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export XDG_CACHE_HOME="$root/cache" NUMBA_CACHE_DIR="$root/numba"
export TMPDIR="$root/tmp/$SLURM_JOB_ID" MPLCONFIGDIR="$root/mpl" NCPU=$((SLURM_CPUS_PER_TASK/2))
mkdir "$TMPDIR"
export WIDE_DEADLINE=$(( $(date +%s) + 60*${DPM_INTERACTIVE%% *} - 90 ))
sha256sum results/summary/v227_plan.json docs/protocol_v227.md src/deep_pm/*227.py scripts/v227-worker.sh > "$root/$SLURM_JOB_ID.source"
(
  while sleep 10;do
    size=$(du -sk "$root" 2>/dev/null |cut -f1) || continue
    n=$(find "$root" |wc -l)
    echo "$(date -Is) $size $n" >> "$root/$SLURM_JOB_ID.space"
    if ((size>1650000000 || n>97000));then scancel "$SLURM_JOB_ID"; exit;fi
  done
) &
watch=$!
trap 'kill "$watch" 2>/dev/null || true' EXIT
/usr/bin/time -v srun --mpi=none --resv-ports=0 --network=no_vni -N1 -n1 -c "$SLURM_CPUS_PER_TASK" "$HOME/.conda/envs/desi_env/bin/python" -um "deep_pm.${1}_v227" "${@:2}"
