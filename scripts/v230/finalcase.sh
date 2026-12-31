set -e
source queue.sh
run sql bash -ec 'python -Bu xcheck.py; python -Bu verify_raw.py'
run env python -Bu env230.py
finish
