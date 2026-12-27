#!/bin/bash
set -euo pipefail
umask 077
root="$PSCRATCH/deep-proper-motion/v2.23"
cd "$1"; shift
echo "$SLURM_JOB_ID $DPM_ACCOUNT interactive $DPM_INTERACTIVE $*" >> "$root/private_jobs.txt"
exec > "$root/$SLURM_JOB_ID.log" 2>&1
base="$PSCRATCH/deep-proper-motion"
export PYTHONPATH="$PWD/src:$base/v2.4/code:$base/v2.2/runtime:$base/v2.3/release-85e7040/src:$HOME/projects/deep-proper-motion/.runtime"
export PYTHONDONTWRITEBYTECODE=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TMPDIR="$root/tmp/$SLURM_JOB_ID" MPLCONFIGDIR="$root/mpl"
mkdir "$TMPDIR"
export NCPU=$((SLURM_CPUS_PER_TASK/2))
if [[ $1 == storage ]]; then
    squeue -rh -u "$USER" -o '%i|%j|%T|%Z' > "$root/$SLURM_JOB_ID.queue"
    sacct -XPn -j "$(awk '{print $1}' "$root/private_jobs.txt" | paste -sd,)" -o jobid,jobname,state,restarts > "$root/$SLURM_JOB_ID.acct"
    date +%s > "$root/$SLURM_JOB_ID.checked"
fi
if [[ $1 == storage && ${2:-} == mapped ]]; then
    set -- replay B
fi
module=deep_pm.accept_${1}_v223
if [[ $1 == storage && ${2:-} == aux ]]; then
    module=deep_pm.auxsafe_v223
    shift
fi
exec srun --mpi=none --resv-ports=0 --network=no_vni -N1 -n1 -c "$SLURM_CPUS_PER_TASK" "$HOME/.conda/envs/desi_env/bin/python" -um "$module" "${@:2}"
