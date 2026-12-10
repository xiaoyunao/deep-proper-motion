#!/usr/bin/env bash
set -euo pipefail
source "${PSCRATCH:?}/deep-proper-motion/v2.4/runtime24.sh"
cd "$1"
shift
work="$PSCRATCH/deep-proper-motion/v2.7"
export PYTHONPATH="$PWD/src:$PYTHONPATH" TMPDIR="$work/tmp/$SLURM_JOB_ID" MPLCONFIGDIR="$work/mpl"
mkdir -p "$TMPDIR" "$MPLCONFIGDIR" "$work/public"
module="${1#deep_pm.}"
exec srun --mpi=none --resv-ports=0 --network=no_vni -N1 -n1 -c "$SLURM_CPUS_PER_TASK" "$python" -um "deep_pm.$module" "${@:2}"
