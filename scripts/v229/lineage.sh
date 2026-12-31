source queue.sh
run chain bash -ec 'python -Bu attr_class.py && python -Bu attr_check.py && python -Bu check_v229.py frozen --frozen "$v/attr/frozen.csv.gz" --classified "$v/attr/classified.csv.gz"'
run trace python -Bu attr_trace.py
finish
