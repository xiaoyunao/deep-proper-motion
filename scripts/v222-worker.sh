#!/bin/bash
set -euo pipefail
umask 077
root=$PSCRATCH/deep-proper-motion/v2.22
cd "$1"
shift
if [[ -n "${DPM_INTERACTIVE:-}" ]]; then
 echo "$SLURM_JOB_ID $DPM_ACCOUNT interactive $DPM_INTERACTIVE $*" >> "$root/private_jobs.txt"
 exec > "$root/$SLURM_JOB_ID.log" 2>&1
fi
source "$PSCRATCH/deep-proper-motion/v2.4/runtime24.sh"
export PYTHONPATH="$PWD/src:$PYTHONPATH" PYTHONDONTWRITEBYTECODE=1 TMPDIR=/dev/shm
export MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
exec srun --mpi=none --resv-ports=0 --network=no_vni -N1 -n1 -c "$SLURM_CPUS_PER_TASK" "$python" -um deep_pm.stellar_"$1"_v222 "${@:2}"
