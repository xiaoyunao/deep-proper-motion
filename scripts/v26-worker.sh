#!/usr/bin/env bash
set -euo pipefail
: "${SLURM_CPUS_PER_TASK:?Use a Slurm allocation}"
base="${PSCRATCH:?}/deep-proper-motion"
source "$base/v2.4/runtime24.sh"
cd "$1"
shift
export PYTHONPATH="$PWD/src:$PYTHONPATH"
export TMPDIR="$base/v2.6/tmp/$SLURM_JOB_ID" MPLCONFIGDIR="$base/v2.6/mpl"
mkdir -p "$TMPDIR" "$MPLCONFIGDIR"
exec srun --mpi=none --resv-ports=0 --network=no_vni -N1 -n1 -c "$SLURM_CPUS_PER_TASK" "$python" -um "deep_pm.$1" "${@:2}" </dev/null
