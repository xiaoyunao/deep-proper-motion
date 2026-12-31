#!/bin/bash
set -euo pipefail
umask 077
cd "$k"
a=$(realpath "${DPM_ARCHIVE:?}")
kit="$a/recovery-8e67c0a"
if ! test -e "$v/cold.json";then
 python -Bu v228_restore.py
 cd "$kit"
 python -IBu "$kit/tests/cold.py" "$a" > "$v/cold.$SLURM_JOB_ID.tmp"
 test -s "$v/cold.$SLURM_JOB_ID.tmp"
 mv -n "$v/cold.$SLURM_JOB_ID.tmp" "$v/cold.json"
 cat "$v/cold.json"
fi
