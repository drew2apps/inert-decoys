"""Theorem 33(a), the Delta5 chart of the pencil, by the memory-bounded sliced implementation (recipes/pencil_dfcr;
its own builder build.py: sympy characteristic polynomial from the reaction list).
  DFC   : 54 (t, a, b)-slices of g^5 (g hMp tau)^5 Delta5(chart); expected 13,550,503 terms, none negative; the slice
          values at 3 random points must add up to an independent exact evaluation (combine_slices.py).
          About 4 minutes, 0.5 GB.
  DFC_R : 876 slices, 8,134,396,274 terms; about 64.5 core-hours, 4.6 GB per worker (--workers N); then the second
          implementation (recipes/pencil_dfcr/second: own builder, Leibniz expansion, own substitution; 77.5 core-hours)
          with --second.  Thm 33(a) for DFC_R.
  --controls : the planted controls of planted_controls.py on DFC (exp, chart, drop, neg; about 10 minutes)
usage: python3 -I pencil_sliced.py DFC|DFC_R [--workers N] [--second] [--controls]
"""
import sys, os, subprocess, shutil, re
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
from lib import runinfo as RI
net = sys.argv[1]
SRC = os.path.join(ROOT, 'recipes', 'pencil_dfcr'); W = os.path.join(ROOT, 'out', 'pencil_' + net)
if '--controls' in sys.argv:
    W = os.path.join(ROOT, 'out', 'pencil_controls')
os.makedirs(W, exist_ok=True)
for f in ('build.py', 'pencil_sliced.py', 'combine_slices.py', 'planted_controls.py', 'run_dfcr_sliced.sh'):
    shutil.copy(os.path.join(SRC, f), W)
if not os.path.isdir(os.path.join(W, 'second')):
    shutil.copytree(os.path.join(SRC, 'second'), os.path.join(W, 'second'))


def run(args, env=None, cwd=W):
    p = subprocess.run(args, cwd=cwd, capture_output=True, text=True, env=dict(os.environ, **(env or {})))
    return p.returncode, p.stdout + p.stderr


if not os.path.exists(os.path.join(W, net + '_ME.json')) and not '--controls' in sys.argv:
    rc, out = run([sys.executable, '-I', 'build.py', net, 'ME']); RI.log('build:', rc, out.strip()[-200:])
if '--controls' in sys.argv:
    rc, out = run([sys.executable, '-I', 'build.py', 'DFC', 'ME'])
    rc, out = run([sys.executable, '-I', 'planted_controls.py'])
    RI.log(out.strip()[-1500:])
    RI.finish(rc == 0, mode='controls')
if net == 'DFC':
    shutil.rmtree(os.path.join(W, 'claims'), ignore_errors=True)
    with open(os.path.join(W, 'w0.log'), 'w') as fh:
        p = subprocess.run([sys.executable, '-I', 'pencil_sliced.py', 'DFC', 'ME', 'a,b'], cwd=W, stdout=fh, stderr=subprocess.STDOUT,
                           env=dict(os.environ, STEP1='0', GROUP='1', SHARD='0/2', CLAIMDIR=os.path.join(W, 'claims')))
    rc, out = run([sys.executable, '-I', 'combine_slices.py', '--expect', '54', 'w0.log'])
    RI.log(out.strip()[-600:])
    m = re.search(r'TOTAL terms (\d+) negative (\d+)', out)
    ok = rc == 0 and out.strip().endswith('PASS') and m and int(m.group(1)) == 13550503 and int(m.group(2)) == 0
    RI.finish(bool(ok), net=net, total=m and int(m.group(1)))
nw = sys.argv[sys.argv.index('--workers') + 1] if '--workers' in sys.argv else '4'
rc, out = run(['sh', 'run_dfcr_sliced.sh', nw])
rc, out = run([sys.executable, '-I', 'combine_slices.py', '--expect', '876'] + sorted(f for f in os.listdir(W) if re.match(r'(w\d+|shard.*)\.log$', f)))
RI.log(out.strip()[-600:])
m = re.search(r'TOTAL terms (\d+) negative (\d+)', out)
ok = rc == 0 and out.strip().endswith('PASS') and m and int(m.group(1)) == 8134396274 and int(m.group(2)) == 0
if ok and '--second' in sys.argv:
    S = os.path.join(W, 'second')
    rc, out = run(['sh', 'run_second.sh', nw], cwd=S)
    rc, out = run([sys.executable, '-I', 'modp_direct.py'], cwd=S)
    rc, out = run([sys.executable, '-I', 'compare_second.py'], cwd=S)
    RI.log(out.strip()[-600:]); ok &= rc == 0 and 'PASS' in out
    # every slice of the second implementation against the recorded term count, sign count and SHA-256
    import json, glob
    exp = json.load(open(os.path.join(ROOT, 'expected', 'pencil_dfcr_slices.json')))
    got = {}
    for f in glob.glob(os.path.join(S, 'second_w*.jsonl')):
        for l in open(f):
            if l.strip():
                r = json.loads(l); got['%d_%d_%d' % tuple(r['slice'])] = r
    bad = [k for k, e in exp.items() if k not in got or any(got[k].get(x) != e[x] for x in e)]
    RI.log('second implementation: %d of %d slices equal to the recorded counts and SHA-256' % (len(exp) - len(bad), len(exp)))
    ok &= not bad
RI.finish(bool(ok), net=net)
