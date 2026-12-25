#!/bin/sh
# Reproduce the n-site Hopf certificates. Quick: exact crossings + ball-arithmetic l1 (about 10 s).
# --sim adds the float simulation (about 40 s); --lean rebuilds the four Lean endpoint certificates (about 5 min).
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
cd "$HERE"
T=$(mktemp -d)
cp nlib.py hopfcert.py l1ball.py cases.py simcheck.py gen_lean.py n1_check.py CycleHopfLib.lean "$T"/
cd "$T"
python3 -I cases.py --write > cases.out
python3 -I n1_check.py | tee n1.out; ! grep -v "negative 0" n1.out | grep -q pattern
python3 -I - <<'PY'
import json, glob
ok = True
for f in sorted(glob.glob('cert_*.json')):
    d = json.load(open(f)); good = d['certified_crossing'] and d['l1_negative']; ok &= good
    print(d['case'], 'crossing', d['certified_crossing'], 'l1<0', d['l1_negative'])
assert ok
PY
norm() { python3 -c "import json,sys;d=json.load(open(sys.argv[1]));d.pop('seconds');print(json.dumps(d,sort_keys=True))" "$1"; }
for c in 3site_irreversible 3site_reversible_small 3site_reversible_O1 3site_mixed_E_only 4site_irreversible 4site_reversible; do
  norm "cert_$c.json" > new.json; norm "$HERE/cert_$c.json" > old.json
  if cmp -s new.json old.json; then echo "$c matches stored certificate"
  else echo "$c differs from stored certificate"; exit 1; fi
done
case " $* " in *" --sim "*) python3 -I simcheck.py cert_3site_irreversible.json;; esac
case " $* " in *" --lean "*)
  command -v lean >/dev/null || { echo "skipped: lean not found"; exit 0; }
  for c in 3site_irreversible 3site_reversible_O1 4site_irreversible 4site_reversible; do
    { cat CycleHopfLib.lean; python3 -I gen_lean.py cert_$c.json; } > Hopf_$c.lean
    cmp -s Hopf_$c.lean "$HERE/lean/Hopf_$c.lean" || { echo "generated Lean for $c differs"; exit 1; }
    lean Hopf_$c.lean && echo "lean $c ok"
  done;;
esac
echo "CI OK"
