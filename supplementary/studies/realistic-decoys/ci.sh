#!/bin/sh
# quick checks (~40 s): saddle scan, firing/feasibility scan, cell-range frontier
set -e
cd "$(dirname "$0")"
python3 -I scan_saddles.py
python3 -I fire_scan.py
python3 -I cell_range.py
echo "realistic-decoys CI OK"
