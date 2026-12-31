set -eu
cd "$DPM_ARCHIVE/recovery-8e67c0a"
python -IBu tests/runtime.py "$DPM_ARCHIVE" > "$v/cold-$SLURM_JOB_ID.json"
cmp "$b/v2.28/cold.json" "$v/cold-$SLURM_JOB_ID.json"
echo recovered
