"""Proposition "D6pos" (Conjecture 33(b), case D6 > 0, decoy on M in DFC): Delta5 of Q_t = r + t*lambda*D is
positive on {D6 > 0}.  recipes/d6pos (its own builder build.py, sympy charpoly from the reaction list):
lemma_q.py (quadratic-factor identities), chart_signs.py (the three charts P2, P1a, P1b cover {D6 > 0}, denominators
positive), delta5_check.py (Delta5 against Gaussian elimination and the resultant), chart_check.py (each chart image
of Delta5, slice by slice in t, and on the chart boundaries: no negative coefficient; exact spot check per slice).
Expected TOTAL lines: P2 4,859,126; P1a 32,148,741; P1b 235,607,946 terms, negative 0 (expected/d6pos/*.log).
  --chart P2|P1a|P1b|all   (default all; P2 about 2 min, P1a about 5 min, P1b about 25 min; peak about 1 GB)
  --independent            the second implementation (recipes/d6pos/independent: own builder, own chart routine)
Planted control --plant flip: the t^0 slice of Delta5 negated (chart P2; must FAIL).  (Negating only its largest
coefficient is not detected: that monomial is dominated in every image coefficient.)
"""
import sys, os, subprocess, shutil, re
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
from lib import runinfo as RI
a = sys.argv[1:]
which = a[a.index('--chart') + 1] if '--chart' in a else 'all'
plant = a[a.index('--plant') + 1] if '--plant' in a else None
SRC = os.path.join(ROOT, 'recipes', 'd6pos'); W = os.path.join(ROOT, 'out', 'd6pos')
shutil.rmtree(W, ignore_errors=True); shutil.copytree(SRC, W)
EXP = {'P2': 4859126, 'P1a': 32148741, 'P1b': 235607946}
BND = {'P2': ('w', []), 'P1a': ('sig,z', []), 'P1b': ('z', ['a,b'])}


def run(args, env=None, cwd=W):
    p = subprocess.run([sys.executable, '-I'] + args, cwd=cwd, capture_output=True, text=True, env=dict(os.environ, **(env or {})))
    return p.returncode, p.stdout + p.stderr


ok = True; info = {}
if '--independent' in a:
    I = os.path.join(W, 'independent')
    for step in (['mybuild.py'], ['mydelta.py'], ['lemq_charts.py'], ['mychart.py']):
        rc, out = run(step, cwd=I); ok &= rc == 0
        RI.log(' '.join(step), 'rc', rc, out.strip().splitlines()[-1][-200:] if out.strip() else '')
    RI.finish(ok, mode='independent')
rc, out = run(['lemma_q.py']); ok &= rc == 0 and 'False' not in out; RI.log('lemma_q:', 'ok' if ok else out[-300:])
rc, out = run(['build.py', 'DFC', 'M']); ok &= rc == 0
rc, out = run(['chart_signs.py']); good = rc == 0 and 'ALL POSITIVE' in out and 'c0 identity: c0 = hMpE*hMpF*e  OK' in out
ok &= good; RI.log('chart_signs:', good)
if plant != 'flip':
    rc, out = run(['delta5_check.py', '12']); good = rc == 0 and 'agrees with Gaussian elimination and resultant' in out
    ok &= good; RI.log('delta5_check:', good)
for ch in (['P2', 'P1a', 'P1b'] if which == 'all' else [which]):
    env = {'BND': BND[ch][0]}
    if plant == 'flip':
        env['PLANT_FLIP'] = '1'
    rc, out = run(['chart_check.py', ch, '5'] + BND[ch][1], env)
    m = re.search(r'TOTAL terms (\d+) negative (\d+)', out)
    tot, neg = (int(m.group(1)), int(m.group(2))) if m else (None, None)
    good = rc == 0 and m is not None and neg == 0 and not re.search(r'negative [1-9]', out) and tot == EXP[ch]
    ok &= good; info[ch] = [tot, neg]
    RI.log('chart %s: TOTAL terms %s negative %s %s' % (ch, tot, neg, '' if good else '<-- FAIL'))
    open(os.path.join(W, ch + '.log'), 'w').write(out)
RI.finish(ok, charts=info, plant=plant)
