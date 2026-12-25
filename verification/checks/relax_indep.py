"""Thm 3.5, remark: an independent computation of the singular-limit data of the decoy on MpE (other coordinates, exact
resultants, mpmath interval arithmetic instead of Arb; checks/relax/replicate_manifold.py): the folds, the signs of the
slow flow, and T0 in [82.5179445, 82.5179648] (outward rounding of the computed [82.51794456, 82.51796479]).  About 2 minutes.  usage: python3 -I relax_indep.py"""
import sys, os, re, subprocess
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
from lib import runinfo as RI
W = os.path.join(ROOT, 'out', 'relax'); os.makedirs(W, exist_ok=True)
p = subprocess.run([sys.executable, '-I', os.path.join(ROOT, 'checks', 'relax', 'replicate_manifold.py')],
                   env=dict(os.environ, REPL_OUT=os.path.join(W, 'replicate_manifold.json')), capture_output=True, text=True)
RI.log(p.stdout.strip()[-1500:], p.stderr.strip()[-300:])
m = re.search(r'T0 in \[([0-9.]+), ([0-9.]+)\]', p.stdout)
ok = p.returncode == 0 and 'REPLICATED' in p.stdout and m and float(m.group(1)) >= 82.5179445 and float(m.group(2)) <= 82.5179648
RI.finish(bool(ok), T0=[m.group(1), m.group(2)] if m else None)
