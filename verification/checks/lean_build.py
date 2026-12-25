"""Lean kernel checks (lean/README.md): runs lean/build_lean.sh; PASS iff its last line is LEAN ALL OK.
Needs Lean 4.24.0 (lean, lake on PATH, or LEAN_BIN).  About 25 min, peak 5.7 GB.  usage: python3 -I lean_build.py"""
import sys, os, subprocess
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
from lib import runinfo as RI
p = subprocess.run(['bash', os.path.join(ROOT, 'lean', 'build_lean.sh')], capture_output=True, text=True)
RI.log(p.stdout.strip()[-3000:]); RI.log(p.stderr.strip()[-500:])
RI.finish(p.returncode == 0 and p.stdout.strip().endswith('LEAN ALL OK'))
