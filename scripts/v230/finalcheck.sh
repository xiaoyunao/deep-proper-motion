set -e
source queue.sh
run sql bash -ec 'python -Bu xcheck.py;python -Bu verify_raw.py'
finish
