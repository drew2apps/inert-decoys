"""Landing condition (G6) by validated transport, for Theorem relax (decoy on MpE, Example main; `main`) and Example
second (decoy on MpF, totals (25, 8, 15); `ex2`).  checks/relax/landing{,_ex2}/run_landing.sh, run in a scratch copy:
local exit from each fold (cone condition, Wazewski exit disc; localexit.py), Krawczyk enclosure of each landing
equilibrium with a certified quadratic Lyapunov basin (basin.py), an a-posteriori tube around a cubic Hermite
interpolant carried in the fold coordinate s and then in time into the basin (tube.py in checkpointed chunks,
tube_t.py); PASS iff both folds end "INSIDE: True".  Checkpoints are JSON, sealed with SHA-256 hashes of their inputs
and of their own payload (ckauth.py); a stale, edited or non-switch checkpoint is refused.  --faults then runs
fault_tests.sh (wrong fold, basin 10x too small, k1 x 1.00001, start fraction 1.5, edited checkpoint radius or centre,
resealed checkpoint without the switch flag, basins.json changed after the s-phase): every fault must be detected.
The fold input of `main` is cert_manifold.json written by checks/relax/cert_manifold.py (run first if absent), copied
into the work folder so that later runs of `relax` cannot change it under the sealed checkpoints.
Estimates (one core, below 0.5 GB): main about 25 min (+ 6 min faults); ex2 about 25 min (+ 6 min).
--smoke runs only the local exit and basin steps (about 30 s; a test of the set-up, not the statement).
usage: python3 -I relax_landing.py main|ex2 [--faults] [--smoke]"""
import sys, os, json, subprocess, shutil
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
from lib import runinfo as RI
which = sys.argv[1]
SRC = os.path.join(ROOT, 'checks', 'relax', 'landing' if which == 'main' else 'landing_ex2')
W = os.path.join(ROOT, 'out', 'relax_landing_' + which); shutil.rmtree(W, ignore_errors=True); shutil.copytree(SRC, W)
env = dict(os.environ)
if which == 'main':
    cert = os.path.join(ROOT, 'out', 'relax', 'cert_manifold.json')
    if not os.path.exists(cert):
        os.makedirs(os.path.dirname(cert), exist_ok=True)
        subprocess.run([sys.executable, '-I', os.path.join(ROOT, 'checks', 'relax', 'cert_manifold.py')], env=dict(env, CERT_OUT=cert), check=True)
    shutil.copy(cert, os.path.join(W, 'cert_manifold.json'))      # private copy: the checkpoints hash their inputs
    env.update(STUDY_DIR=os.path.join(ROOT, 'checks', 'relax'), CERT_JSON=os.path.join(W, 'cert_manifold.json'))
ok = True
if '--smoke' in sys.argv:
    steps = (['folds_ex2.py'] if which == 'ex2' else []) + ['localexit.py', 'basin.py']
    for s in steps:
        p = subprocess.run([sys.executable, '-I', os.path.join(W, s)], cwd=W, env=env, capture_output=True, text=True)
        RI.log(s, 'rc', p.returncode, (p.stdout.strip().splitlines() or [''])[-1][:200], p.stderr.strip()[-200:])
        ok &= p.returncode == 0
    RI.finish(ok, which=which, smoke=True)
p = subprocess.run(['sh', os.path.join(W, 'run_landing.sh')], cwd=W, env=env, capture_output=True, text=True)
RI.log(p.stdout.strip()[-1500:], p.stderr.strip()[-500:])
ok = p.returncode == 0 and 'fibre landing certified for both folds' in p.stdout
for f in ('A', 'B'):
    fn = os.path.join(W, 'tube_t_%s.log' % f)
    good = os.path.exists(fn) and 'INSIDE: True' in open(fn).read()
    RI.log('fold %s: time phase ends inside the certified basin: %s' % (f, good)); ok &= good
if ok and '--faults' in sys.argv:
    p = subprocess.run(['sh', os.path.join(W, 'fault_tests.sh')], cwd=W, env=env, capture_output=True, text=True)
    RI.log(p.stdout.strip()[-2000:]); ok &= p.returncode == 0 and 'fault tests OK' in p.stdout
RI.finish(ok, which=which, faults='--faults' in sys.argv)
