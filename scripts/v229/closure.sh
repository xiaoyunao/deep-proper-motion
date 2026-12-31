set -eu
# Completed one-off archival operation omitted. This wrapper performs readback only.
source queue.sh
run cold bash cold.sh
run flags python -Bu attr_flags.py
run confirm bash -ec 'python -Bu attr_check.py && python -Bu check_v229.py frozen --frozen "$v/attr/frozen.csv.gz" --classified "$v/attr/classified.csv.gz"'
run p2c python -Bu fields.py verify
run p2b python -Bu groups.py verify
run p2a python -Bu zero_verify.py
finish
