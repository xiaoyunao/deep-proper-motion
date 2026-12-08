#!/usr/bin/env bash
set -euo pipefail
: "${SLURM_CPUS_PER_TASK:?Use a Slurm allocation}"
base="${PSCRATCH:?}/deep-proper-motion"
work="$base/v2.5"
source "$base/v2.4/runtime24.sh"
export PYTHONPATH="$(cd "$(dirname "${BASH_SOURCE[0]}")/../src" && pwd):$PYTHONPATH"
export TMPDIR="$work/tmp" MPLCONFIGDIR="$work/mpl"
mkdir -p "$TMPDIR" "$MPLCONFIGDIR"
module=$1
shift
exec srun --mpi=none --resv-ports=0 --network=no_vni -N1 -n1 -c "$SLURM_CPUS_PER_TASK" "$python" -um "deep_pm.$module" "$@"
