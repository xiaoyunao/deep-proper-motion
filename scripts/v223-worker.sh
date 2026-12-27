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
    if [[ ${2:-} == spill || ${2:-} == cohort || ${2:-} == legacycheck ]]; then
        ids=$(python3 -c 'import json,sys;print(",".join(json.load(open(sys.argv[1]))["replacements"]))' "$root/private_oldjobs.json")
        SLURM_TIME_FORMAT=%s sacct -XPn -j "$(paste -sd, "$base/v2.5/private_allocations.txt"),$ids" -o jobid,jobname,state,restarts,start,end,submitline%1200 > "$root/$SLURM_JOB_ID.oldacct"
    fi
    if [[ ${2:-} == pending || ${2:-} == cohort || ${2:-} == legacycheck ]]; then
        ids=$(python3 -c 'import json,sys;print(",".join(json.load(open(sys.argv[1])).values()))' "$root/private_earlyjobs.json")
        SLURM_TIME_FORMAT=%s sacct -nP -j "$ids" -o jobid,jobname,state,start,end,exitcode > "$root/$SLURM_JOB_ID.earlyacct"
    fi
    # Keep each live queue reply. Only a newly observed, unchanged, exclusive
    # RUNNING allocation can renew the scheduler timestamp for its own stage.
    f="$root/$SLURM_JOB_ID"
    date +%s > "$f.checked"
    if [[ ${2:-} == legacycheck || " $* " == *" dry "* || " $* " == *" C "* ]]; then
        cp "$f.checked" "$f.initial"
        (
            set -C
            while sleep 35; do
                now=$(date +%s)
                next="$f.$now"
                if squeue -rh -u "$USER" -o '%i|%j|%T|%Z' > "$next.queue" &&
                   cmp -s "$f.queue" "$next.queue" &&
                   awk -F'|' -v job="$SLURM_JOB_ID" 'NR==1 && $1==job && $2=="dpm223-storage" && $3=="RUNNING" {ok=1} END {exit !(ok && NR==1)}' "$next.queue"; then
                    echo "$now" > "$next.observed"
                    cp "$next.observed" "$next.handoff"
                else
                    echo 0 > "$next.handoff"
                fi
                mv "$next.handoff" "$f.checked"
            done
        ) &
        monitor=$!
        trap 'kill "$monitor" 2>/dev/null || true' EXIT
    fi
fi
if [[ $1 == storage && ${2:-} == mapped ]]; then
    set -- replay B
fi
module=deep_pm.accept_${1}_v223
if [[ $1 == retention ]]; then module=deep_pm.retention_v223; fi
if [[ $1 == maps && ${2:-} == camera ]]; then module=deep_pm.accept_camera_v223; fi
if [[ $1 == storage && ${2:-} == cohort ]]; then
    module=deep_pm.cohort_v223
    shift
fi
if [[ $1 == storage && ${2:-} == legacycheck ]]; then
    module=deep_pm.legacycheck_v223
    shift
fi
if [[ $module == deep_pm.legacycheck_v223 || $module == deep_pm.cohort_v223 || $1 == replay || ( $1 == storage && ${3:-} == B ) ]]; then
    export MPLCONFIGDIR="$TMPDIR/mpl"
    mkdir "$MPLCONFIGDIR"
    cp -p "$root/mpl/fontlist-v330.json" "$MPLCONFIGDIR/"
fi
if [[ $1 == storage && ${2:-} == aux ]]; then
    module=deep_pm.auxsafe_v223
    if [[ ${3:-} == dry || ${3:-} == C ]]; then module=deep_pm.auxclose_v223; fi
    shift
fi
if [[ $1 == storage && ${2:-} == spill ]]; then
    module=deep_pm.spillsafe_v223
    if [[ ${3:-} == dry || ${3:-} == C ]]; then module=deep_pm.facade_v223; fi
    shift
fi
if [[ $1 == storage && ${2:-} == pending ]]; then
    module=deep_pm.pending_v223
    if [[ ${3:-} == dry || ${3:-} == C ]]; then module=deep_pm.lineage_v223; fi
    shift
fi
srun --mpi=none --resv-ports=0 --network=no_vni -N1 -n1 -c "$SLURM_CPUS_PER_TASK" "$HOME/.conda/envs/desi_env/bin/python" -um "$module" "${@:2}"
