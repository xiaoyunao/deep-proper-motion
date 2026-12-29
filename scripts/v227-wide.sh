#!/bin/bash
set -euo pipefail
umask 077
cd "$1"
minutes=$2; shift 2
b="$PSCRATCH/deep-proper-motion"
root=$b/v2.27
export PYTHONPATH="$PWD/src:$b/v2.26/run/src:$b/v2.25/run/src:$b/v2.24/run/src:$b/v2.23/run/src:$b/v2.4/code:$b/v2.2/runtime:$b/v2.3/release-85e7040/src:$HOME/projects/deep-proper-motion/.runtime"
export PYTHONDONTWRITEBYTECODE=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export XDG_CACHE_HOME="$root/cache" NUMBA_CACHE_DIR="$root/numba"
export TMPDIR="$root/tmp/$SLURM_JOB_ID" MPLCONFIGDIR="$root/mpl"
mkdir "$TMPDIR"
sha256sum results/summary/v227_plan.json docs/*v227.md src/deep_pm/*227.py scripts/v227-* > "$root/$SLURM_JOB_ID.source"
export WIDE_DEADLINE=$(( $(date +%s) + 60*minutes - 120 ))
(
  while sleep 30;do
    size=$(du -sk "$root" 2>/dev/null |cut -f1) || continue
    n=$(find "$root" |wc -l)
    echo "$(date -Is) $size $n" >> "$root/$SLURM_JOB_ID.space"
    if ((size>1650000000 || n>97000));then scancel "$SLURM_JOB_ID"; exit;fi
  done
) &
watch=$!
trap 'kill "$watch" 2>/dev/null || true' EXIT
lanes=1
if [[ "$1" = wide ]];then lanes=$2;fi
export NCPU=$((128/lanes))
/usr/bin/time -v srun --mpi=none --resv-ports=0 --network=no_vni --kill-on-bad-exit=0 -N "$SLURM_NNODES" -n "$((SLURM_NNODES*lanes))" --ntasks-per-node="$lanes" --cpu-bind=cores -c "$((2*NCPU))" "$HOME/.conda/envs/desi_env/bin/python" -um "deep_pm.${1}_v227" "${@:2}"
