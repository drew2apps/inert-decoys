"""Lemma P and Theorem nsite (multisite cycles), exact rational arithmetic (checks/nsite/, run in a scratch copy).
  Lemma P: c_T from det W det Z equals the coefficients of the reduced determinant from an own Bareiss expansion for
      n <= 3 (nsite_closed_form.py), and p0 = (prod phi^3)(prod h) P(x) and r0 = (prod phi^3)(prod h) x_X dP/dx_X agree
      with the constant terms of the numeric characteristic polynomials (nsite_tools.reduced: Jacobian K diag(h), exact
      Faddeev-LeVerrier) at random rational states for n = 2..6, every species X;
  (a) base saddles of Table nsiteD (state_dependence.py: P < 0 and the stated signs of x_X dP/dx_X, 14 witnesses);
  (b) the identity (S_M+E+F) H = ((S_M+E+F) S' + E S_M) G + R, symbolic and in full variables for n <= 6
      (end_complex_cert.py);
  (c) the two n = 3 states of Table nsiteG are saddles with nR(p) = 1, nR(r) = 2, W < 0 and strictly non-firing (exact
      Sturm isolation of the positive roots of Re and L), and their padded lifts (eps = 1/1000) stay strictly
      non-firing at n = 4, 5, 6 (pad.py); independent route (ODE right-hand side differentiated by sympy):
      verify_witnesses.py on the stored witnesses;
  (d) double zero with (H1)-(H3) and ab < 0 at the example and in the padded limit (hopf_nd.py, hopf_pad_limit.py);
  binding variants: p0 and the clamped r0 factor as stated, n <= 4 (revfactor.py 4), and the lifts with unbinding
      fluxes phi/1000 stay strictly non-firing (rev_nofire.py).
--all also runs test_firing2.py and test_firing_patch.py (stored n = 4, 5 non-firing witnesses; about 15 minutes).
Planted control --plant table: the first Table nsiteG state (M1F) replaced by the stored state where the same decoy
gives a double zero (a firing state): the strict non-firing check at n = 3 must fail.
usage: python3 -I nsite_all.py [--all] [--plant table]"""
import sys, os, json, subprocess, shutil, random
from fractions import Fraction as Fr
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
from lib import runinfo as RI
plant = sys.argv[sys.argv.index('--plant') + 1] if '--plant' in sys.argv else None
W = os.path.join(ROOT, 'out', 'nsite' + ('_ctl' if plant else '')); shutil.rmtree(W, ignore_errors=True)
shutil.copytree(os.path.join(ROOT, 'checks', 'nsite'), W)
ok = True
def check(name, cond):
    global ok
    ok = ok and bool(cond); RI.log(('PASS ' if cond else 'FAIL ') + name)
if plant == 'table':
    f = os.path.join(W, 'checks', 'firing_survey_n5_s1.json'); d = json.load(open(f))
    d['3']['witnesses']['M1F nofire'] = d['3']['witnesses']['M1F hopf']; json.dump(d, open(f, 'w'))
def run(rel, *args, expect=None):
    p = subprocess.run([sys.executable, '-I', os.path.join(W, rel)] + list(args), cwd=os.path.dirname(os.path.join(W, rel)), capture_output=True, text=True)
    tail = p.stdout.strip().splitlines()[-1] if p.stdout.strip() else p.stderr.strip()[-300:]
    RI.log('%s %s: rc %d :: %s' % (rel, ' '.join(args), p.returncode, tail[:200]))
    return p
if plant:
    p = run('w4/pad.py', '3')
    good = p.returncode == 0 and "'n': 3, 'X': 'M1F'" in p.stdout and "'strict_nofire': True" in [l for l in p.stdout.splitlines() if "'n': 3, 'X': 'M1F'" in l][0] if p.returncode == 0 else False
    check('Table nsiteG state (M1F): strict non-firing at n = 3', good)
    RI.finish(ok, plant=plant)
p = run('checks/nsite_closed_form.py', '7')
rep = json.load(open(os.path.join(W, 'checks', 'nsite_closed_form.json')))
check('Lemma P: c_T table, own Bareiss expansion agrees for n <= 3', all(rep[str(n)].get('own_bareiss_mismatches', 0) == 0 for n in (1, 2, 3)) and p.returncode == 0)
sys.path.insert(0, os.path.join(W, 'checks'))
import nsite_tools as NT, nsite_closed_form as NC
rng = random.Random(5); bad = 0; tested = 0
for n in range(2, 7):
    sp = NC.species(n)
    for _ in range(2):
        x = {s: Fr(rng.randint(1, 99), rng.randint(1, 99)) for s in sp}; phi = [Fr(rng.randint(1, 50), rng.randint(1, 50)) for _ in range(n)]
        h = [1 / x[s] for s in sp]; pre = Fr(1)
        for f_ in phi: pre *= f_ ** 3
        for hh in h: pre *= hh
        p0 = NT.reduced(n, phi, h)[0]; P = NT.P_closed(n, x)
        bad += p0 != pre * P; tested += 1
        for i, X in enumerate(sp):
            r0 = NT.reduced(n, phi, h, clamp=i)[0]
            xd = dict(x); xd[X] = Fr(0); dP = (P - NT.P_closed(n, xd)) / x[X] * x[X]     # P is multilinear: x_X dP/dx_X = P - P|_{x_X = 0}
            bad += r0 != pre * dP; tested += 1
check('Lemma P: p0 and every clamped r0 equal the closed form at %d random states and species, n = 2..6' % tested, bad == 0)
p = run('checks/state_dependence.py'); check('(a) Table nsiteD base saddles (14 witnesses)', p.returncode == 0 and 'ok 14 witnesses' in p.stdout)
p = run('checks/end_complex_cert.py'); check('(b) end-complex identity, symbolic and in full variables', p.returncode == 0 and 'True' in p.stdout and 'False' not in p.stdout)
p = run('w4/pad.py', '6')
lines = [l for l in p.stdout.splitlines() if l.startswith('{')]
check('(c) Table nsiteG states strictly non-firing at n = 3 and their lifts at n = 4, 5, 6 (8 states)',
      p.returncode == 0 and len(lines) == 8 and all("'strict_nofire': True" in l and "'W_neg': True" in l and "'nRp': 1, 'nRr': 2" in l and "'p0_neg': True" in l for l in lines))
p = run('checks/verify_witnesses.py', 'firing_survey_n5_s1.json'); check('(c) independent route on the stored witnesses', p.returncode == 0)
p = run('w4/hopf_nd.py'); check('(d) double zero with (H1)-(H3) and ab < 0 at the example', p.returncode == 0 and "'ab_sign': -1" in p.stdout)
p = run('w4/hopf_pad_limit.py'); check('(d) padded limit keeps ab < 0', p.returncode == 0)
p = run('w4/revfactor.py', '4'); check('binding variants: factorisation of p0 and r0, n <= 4', p.returncode == 0 and "'mismatches': 0" in p.stdout)
p = run('w4/rev_nofire.py'); check('binding variants: lifts with small unbinding fluxes stay strictly non-firing', p.returncode == 0 and "'strict_nofire': True" in p.stdout)
if '--all' in sys.argv:
    p = run('w4/test_firing2.py'); check('stored n = 4, 5 non-firing witnesses (firing2)', p.returncode == 0 and 'False' not in p.stdout.replace("'fires': False", ''))
    p = run('w4/test_firing_patch.py'); check('stored witnesses (patched firing.py)', p.returncode == 0)
RI.finish(ok, plant=plant)
