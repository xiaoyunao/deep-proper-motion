#!/bin/bash
# Use a clean checkout of the signed research branch. No plotting, no network.
set -euo pipefail
cd "$(dirname "$0")/../.."
s=scripts/v230
d=results/plot_data/v230
python3 -B "$s/manifest.py" .
python3 -B "$s/kit/check_v230.py" . --sky "$d/sky"
python3 -B "$s/audit_sky.py" "$d"
python3 -B "$s/yield_check.py" "$d/yield"
python3 -B "$s/trace_check.py" "$d/trace"
python3 -B "$s/clusters_public.py" --data "$d/clusters" --v229 results/plot_data/v229
python3 -B "$s/signed_check.py" "$d/fields" results/plot_data/v229
python3 -B "$s/signed_handoff.py" "$d/fields"
