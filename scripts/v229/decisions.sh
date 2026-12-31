source queue.sh
run space python -Bu zero_space.py
run geom bash -ec 'export ZERO_CPUS=5;(cd "$b/v2.27/run" && python -Bu "$k/zero_visit.py") && python -Bu zero_geom.py'
run storage python -Bu storage.py
rc=0;finish || rc=1
python -Bu zero_verify.py >"$v/verifyzero-$SLURM_JOB_ID.txt" 2>&1 || rc=1
exit $rc
