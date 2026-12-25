#!/bin/bash
# Study H CI (< 3 min on one core, excluding the Lean builds; add --lean for build_seq.sh + build_wit.sh, ~4 min more)
set -e; cd "$(dirname "$0")"
python3 -I ids.py NINE | tee /dev/stderr | grep -q "'A5': (474, 0)"
python3 -I check_cb_points.py
python3 -I ids.py NINE_R | grep -q "'ident_ME': (464, 0)"
python3 -I bt/bt.py ../decoy-criterion/double_zero_example.json | grep -q "b = -1829692085/259929687889"
python3 -I bt/bt_check2.py ../decoy-criterion/double_zero_example.json | grep -q "sign(ab) = -1"
python3 -I bt/hopf_l1.py ../decoy-criterion/double_zero_example.json | head -2
python3 -I beyond/thmD.py NINE 60 3 | grep -q "'ok': True"
if [ "$1" = "--lean" ]; then lean/build_seq.sh; witness/build_wit.sh; fi
echo "CI OK"
