#!/bin/bash
cd "$(dirname "$0")"
for s in 11 12 13; do for net in NINE NINE_R; do for mode in zeta line; do
  timeout 500 python3 -I check_hunt.py $net $mode $s 200 2>/dev/null | tail -1
done; done; done
