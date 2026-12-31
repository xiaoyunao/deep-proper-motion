#!/bin/bash
set -euo pipefail
umask 077
export b="$PSCRATCH/deep-proper-motion"
export v="$b/v2.30"
export k=$v/run
cd "$k"
id="$SLURM_JOB_ID"
echo "$id $*" >> "$v/jobs"
exec >"$v/$id.log" 2>&1
export PYTHONPATH="$k:$b/v2.29/run:$b/v2.28/run:$b/v2.27/run/src:$b/v2.26/run/src:$b/v2.25/run/src:$b/v2.24/run/src:$b/v2.23/run/src:$b/v2.4/code:$b/v2.2/runtime:$b/v2.3/release-85e7040/src:$HOME/projects/deep-proper-motion/.runtime"
export PYTHONDONTWRITEBYTECODE=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export XDG_CACHE_HOME="$v/cache" NUMBA_CACHE_DIR="$v/numba" TMPDIR="$v/tmp/$id" MPLCONFIGDIR="$v/mpl" NCPU=$2
export PATH="${DPM_ENV_BIN:?}:$PATH"
mkdir -p "$TMPDIR"
sha256sum *.py *.sh >"$v/$id.source"
(while sleep 15;do
 size=$(du -sk "$v" 2>/dev/null |cut -f1) || continue
 n=$(find "$v"|wc -l)
 echo "$(date -Is) $size $n" >> "$v/$id.space"
 if ((size>50400000 || n>4890));then scancel "$id";exit;fi
done) &
watch=$!
trap 'kill "$watch" 2>/dev/null || true' EXIT
/usr/bin/time -v srun --mpi=none --resv-ports=0 --network=no_vni -N1 -n1 -c "$SLURM_CPUS_PER_TASK" bash "$1.sh"
