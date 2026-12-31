set -eu
sha256sum -c lock.sha256
(cd kit;sha256sum -c SHA256SUMS)
export PYTHONPATH="$k/kit/sky:$PYTHONPATH"
mkdir -p "$v"/{raw,public/sky}
source queue.sh
run sky bash -ec 'python -B -m unittest discover -s kit/sky -p "test*.py";python -B kit/check_v230.py frozen; python -Bu pilot.py'
run cl python -Bu clusters_probe.py
run tr python -Bu trace_probe.py
finish
