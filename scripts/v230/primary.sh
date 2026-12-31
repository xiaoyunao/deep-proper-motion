set -e
source queue.sh
run pair bash -ec 'python -Bu sky_run.py pair;python -B kit/sky/build_gain.py "$v/public/sky/pair/paired_sky32_pm.csv.gz" "$v/public/sky/paired_gain32.csv.gz"'
run qso python -Bu sky_run.py qso
run freeze python -Bu clusters_freeze.py
run signed bash -ec 'python -Bu signed.py && python -Bu signed.py verify'
run trace python -Bu trace230.py --pilot --workers 3
finish
