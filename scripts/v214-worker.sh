#!/bin/bash
set -euo pipefail
umask 077
source "$PSCRATCH/deep-proper-motion/v2.4/runtime24.sh"
cd "$1"
shift
export PYTHONPATH="$PWD/src:$PYTHONPATH" PYTHONDONTWRITEBYTECODE=1 TMPDIR=/dev/shm
export MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
if [[ "$1" == control && "${DPM_STAGE:-214}" == 215 && -n "${DPM_INTERACTIVE:-}" ]]; then
  echo "$SLURM_JOB_ID $DPM_ACCOUNT interactive $DPM_INTERACTIVE control" >> "$base/v2.15/private_jobs.txt"
  exec > "$base/v2.15/$SLURM_JOB_ID.log" 2>&1
fi
if [[ "$1" == graph && -n "${DPM_INTERACTIVE:-}" ]]; then
  echo "$SLURM_JOB_ID $DPM_ACCOUNT interactive $DPM_INTERACTIVE graph" >> "$base/v2.14/private_jobs.txt"
  exec > "$base/v2.14/$SLURM_JOB_ID.log" 2>&1
fi
if [[ "$1" == inventory ]]; then
  echo "$SLURM_JOB_ID $DPM_ACCOUNT interactive 12 4 inventory" >> "$base/v2.14/private_jobs.txt"
  srun --mpi=none --resv-ports=0 --network=no_vni -N1 -n1 -c 8 "$python" -um deep_pm.stellar_bench_v214 host
  set -- audit
fi
if [[ "$1" == bench && ${2:-} != host ]]; then
  module load pytorch/2.8.0
  export PYTHONPATH="$PWD/src"
  python=$(command -v python)
fi
exec srun --mpi=none --resv-ports=0 --network=no_vni -N1 -n1 -c "$SLURM_CPUS_PER_TASK" "$python" -um deep_pm.stellar_"$1"_v"${DPM_STAGE:-214}" "${@:2}"
