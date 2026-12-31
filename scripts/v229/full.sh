source queue.sh
run scan python -Bu attr_scan.py
run master python -Bu attr_master.py
run fields bash -ec 'python -Bu fields.py && python -Bu fields.py verify'
run ext python -Bu zero_external.py
finish
