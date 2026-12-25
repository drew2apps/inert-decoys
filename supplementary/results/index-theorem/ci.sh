#!/bin/sh
# earlier study `index-theorem` core checks (python-flint, sympy, numpy, scipy).
# Runs in a scratch copy of this folder, placed at the same depth below a scratch repo root whose other top-level
# entries are symlinks to the real repo, so outputs never land in the study folder (check `index-theorem`).
set -e
SRC=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$SRC/../.." && pwd)
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
for e in "$REPO"/*; do ln -s "$e" "$TMP/$(basename "$e")"; done
rm "$TMP/results"; mkdir "$TMP/results"
for e in "$REPO"/results/*; do ln -s "$e" "$TMP/results/$(basename "$e")"; done
rm "$TMP/results/index-theorem"; cp -r "$SRC" "$TMP/results/index-theorem"
cd "$TMP/results/index-theorem"
python3 -I -B g_check.py
python3 -I -B g_nofire2.py
python3 -I -B g_cex.py random_s3_nobss.json 0
python3 -I -B g_census.py | grep -v 'no unstable'
python3 -I -B g_mk.py core | tail -1
python3 -I -B g_mk.py M_MKP3 | tail -1
python3 -I -B g_survey.py NINE 60 9 3
echo CI OK
