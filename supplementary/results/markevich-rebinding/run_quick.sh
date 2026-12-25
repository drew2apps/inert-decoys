#!/bin/sh
# quick reproduction (< 3 min on 1 core): published-constants scan, root-locus check, simulation, figure
set -e; cd "$(dirname "$0")"
python3 check.py && python3 scan.py && python3 near.py && python3 criterion.py && python3 sim.py && python3 figure.py
# longer: knock.py (~2.5 min) -> knock.json; kdscan.py (~4 min) -> kdscan.json; pubkd.py (~40 s) -> pubkd.json
