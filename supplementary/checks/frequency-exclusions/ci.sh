#!/bin/bash
# check `frequency-exclusions` CI (< 3 min, one core): independent exact checks + exact re-decision of the hunt optima.
# Lean rebuild (separate, ~2.5 min, peak 3.7 GB): lean_copy/rebuild.sh
set -e; cd "$(dirname "$0")"; t=$(date +%s)
python3 -I check_exact.py | tail -1
python3 -I check_recheck.py | tail -1
echo "CI OK ($(( $(date +%s) - t )) s)"
