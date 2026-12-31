#!/bin/bash
set -euo pipefail
umask 077
cd "$k"
entry="$b/v2.27/release.json"
q="$b/v2.23/private_quality_frozen.parquet"
run(){ date -Is; /usr/bin/time -f '%e s RSS %M KiB' python -Bu "$@"; }
case "$1" in
pilot*)
 set -C
 (cd "$k/kit" && sha256sum -c SHA256SUMS)
 sha256sum -c pins
 if [[ "$1" = pilot ]]; then run v228_probe.py; fi
 run v228_archive.py self-test
 if ! test -e "$v/source.json"; then python -Bu v228_archive.py plan "$b/v2.27" > "$v/$1.source.tmp" && mv -n "$v/$1.source.tmp" "$v/source.json";fi
 if ! test -s "$v/files.nul"; then python -B v228_archive.py paths "$v/source.json" >"$v/files.nul";fi
 run v228_protect.py pilot
 run v228_catalogue.py --self-test
 run kit/v228_pairs.py --self-test
 run v228_cluster.py --self-test
 run v228_catalogue.py --entry "$entry" --out "$v/$1" --pilot 3 --workers 2 --raster
 run kit/v228_pairs.py --qso-dir "$v/$1" --quality "$q" --pilot --draws 0 --out "$v/${1}_pairs.json"
 ;;
protect*)
 run v228_inventory.py > "$v/inventory_$1.log" 2>&1 & inv=$!
 run v228_cluster.py --entry "$entry" --out "$v/ngc5466_direct.json" --private "$v/ngc5466_delta.parquet" >"$v/ngc_$1.log" 2>&1 & ngc=$!
 res=0
 NCPU=9 run v228_protect.py protect && run v228_bundle.py || res=1
 wait "$ngc" || res=1
 wait "$inv" || res=1
 exit "$res";;
census*)
 if ! test -e "$v/trial/checks.json";then run v228_attach.py trial --pilot 3 --workers 2;fi
 if ! test -e "$v/census/private_cold.json";then run v228_attach.py census --workers 14;fi
 if ! test -e "$v/area/area.json";then run v228_area.py --census "$v/census" --out "$v/area";fi
 run test_census228.py --census "$v/census" --area "$v/area"
 ;;
pairs*)
 res=0
 (
 set -e
 if ! test -e "$v/area/area.json";then
  if [[ -d "$v/area" ]];then test ! -e "$v/area_incomplete_$SLURM_JOB_ID";mv -n "$v/area" "$v/area_incomplete_$SLURM_JOB_ID";fi
  run v228_area.py --census "$v/census" --out "$v/area"
 fi
 run test_census228.py --census "$v/census" --area "$v/area"
 ) > "$v/$1.area" 2>&1 & footprint=$!
 run v228_batch.py check >"$v/$1.extra" 2>&1 & side=$!
 bash v228_cold.sh >"$v/$1.cold" 2>&1 & cold=$!
 (set -e
 if ! test -s "$v/paired_main.json";then run v228_pairs.py --qso-dir "$v/census" --quality "$q" --out "$v/paired_main.json" --draws 2000 --seed 228 --workers 4;fi
 test -s "$v/area/area.json"
 test -s "$v/paired_audit.json" || run test_v228_pairs.py --audit --qso-dir "$v/census" --quality "$q" --pairs "$v/paired_main.json" --root "$b" --out "$v/paired_audit.json" --area "$v/area" --workers 4
 ) & pq=$!
 for stage in "$pq" "$side" "$cold" "$footprint";do wait "$stage" || res=1;done
 exit "$res"
 ;;
equal*)
 if ! test -s "$v/equal.json"; then run v228_equal.py; fi
 run v228_close.py test
 ;;
recheck*)
 run test_census228.py --census "$v/census" --area "$v/area"
 if ! test -s "$v/cold.json"; then run v228_stage_runtime.py;fi
 run v228_close.py test
 ;;
final*)
 if [[ -n "${DPM_VERIFIED_LIST_SHA:-}" ]]; then run v228_close.py apply "$DPM_VERIFIED_LIST_SHA";fi
 if ! test -s "$v/cleanup_summary.json"; then
  a=$(realpath "${DPM_ARCHIVE:?}")
  (cd "$a/recovery-8e67c0a" && python -IBu tests/runtime.py "$a") >"$v/cold_after.$SLURM_JOB_ID.tmp"
  cmp "$v/cold.json" "$v/cold_after.$SLURM_JOB_ID.tmp"
  mv -n "$v/cold_after.$SLURM_JOB_ID.tmp" "$v/cold_after.json"
  run v228_close.py verify
 fi
 if ! test -s "$v/evidence.json"; then
  if ! test -s "${DPM_ARCHIVE:?}/recovery-8e67c0a/v228/manifest.json"; then run v228_evidence.py;fi
  run v228_evidence.py verify
 fi
 ;;
*) exit 3;;
esac
