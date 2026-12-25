#!/bin/sh
#Builds NineRCert one module at a time (2-core / 8 GB machine: lake's parallel build of two
# CharPoly modules runs out of memory). Prints exit code, seconds and peak RSS per module.
set -e
cd "$(dirname "$0")"
for m in SPoly Kron Data Small CharPoly CharPoly1 CharPoly2 CharPoly3 CharPoly4 CharPoly5 CharPoly6 \
         CharPoly7_0 CharPoly7_1 CharPoly7_2 CharPoly7_3 CharPoly7_4 CharPoly7_5 CharPoly7 \
         CharPoly8_0 CharPoly8_1 CharPoly8_2 CharPoly8 CharPoly9 HashD3 Delta3 $EXTRA; do
  printf '%-14s ' "$m"; python3 ../run_timed.py lake build NineRCert.$m > /tmp/nr_build_$m.log; head -1 /tmp/nr_build_$m.log
done
lake build | tail -1
