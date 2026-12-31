set -e
source queue.sh
run spot python -Bu spot.py
run native python -Bu trace_native.py
run trcheck bash -ec 'if [[ ! -f "$v/public/trace/receipt.json" ]]; then python -Bu trace_stats.py; fi;python -Bu trace_check.py'
run leave python -Bu clusters_leave.py
run dd python -Bu clusters_dd.py
run yield python -Bu yields.py
finish
