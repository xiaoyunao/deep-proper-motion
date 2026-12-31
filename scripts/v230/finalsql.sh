set -e
source queue.sh
run sql python -Bu verify_raw.py
run env python -Bu env230.py
finish
