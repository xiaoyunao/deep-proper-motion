#!/bin/bash
set -euo pipefail
umask 077
source "$PSCRATCH/deep-proper-motion/v2.4/runtime24.sh"
cd "$1"
shift
export PYTHONPATH="$PWD/src:$PYTHONPATH" PYTHONDONTWRITEBYTECODE=1 TMPDIR=/dev/shm
export MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
if [[ "$1" == bench ]]; then
  module load pytorch/2.8.0
  export PYTHONPATH="$PWD/src"
  python=$(command -v python)
fi
exec srun --mpi=none --resv-ports=0 --network=no_vni -N1 -n1 -c "$SLURM_CPUS_PER_TASK" "$python" -um deep_pm.stellar_"$1"_v214 "${@:2}"
