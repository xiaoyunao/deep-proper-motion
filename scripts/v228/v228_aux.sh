#!/bin/bash
# Use otherwise-idle cores of the current allocation only. No fresh parent.
set -euo pipefail
umask 077
export b="$PSCRATCH/deep-proper-motion" v="$PSCRATCH/deep-proper-motion/v2.28"
export k=$v/run
cd "$k"
export PYTHONPATH="$b/v2.27/run/src:$b/v2.26/run/src:$b/v2.25/run/src:$b/v2.24/run/src:$b/v2.23/run/src:$b/v2.4/code:$b/v2.2/runtime:$b/v2.3/release-85e7040/src:$HOME/projects/deep-proper-motion/.runtime"
export PYTHONDONTWRITEBYTECODE=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export XDG_CACHE_HOME="$v/cache" NUMBA_CACHE_DIR="$v/numba" TMPDIR="$v/tmp/$1" MPLCONFIGDIR="$v/mpl" NCPU=4
export PATH="${DPM_ENV_BIN:?}:$PATH"
export TMPDIR="$v/tmp/$1"
mkdir "$TMPDIR"
set -C
exec > "$v/$1.step" 2>&1
date -Is
sha256sum "$2"
shift
python -Bu "$@"
date -Is
