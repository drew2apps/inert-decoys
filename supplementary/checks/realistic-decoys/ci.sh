#!/bin/sh
# Quick checks of the realistic-decoy study (about 1 min on one core).
# The model is rebuilt twice at import (data/extraction.json and the SBML copy in this folder) and cross-checked.
set -e
cd "$(dirname "$0")"
python3 -I -c "import sys; sys.path.insert(0, '.'); import mymodel; print('model built twice and cross-checked:', len(mymodel.SPECIES), 'species,', len(mymodel.RX), 'reactions')"
python3 -I bistable.py
echo CI-OK
