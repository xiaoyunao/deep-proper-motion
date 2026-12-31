source queue.sh
run freeze python -Bu attr_freeze.py
run groups bash -ec 'python -Bu groups.py && python -Bu groups.py verify'
run zero env ZERO_CPUS=7 python -Bu zero.py
run cold bash cold.sh
finish
