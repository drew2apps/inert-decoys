"""Prop. 3.8 (design): the first certificate of the four Hopf points, the first Lyapunov coefficients, and the
agreement of the two certificates, compared as enclosures.

Three computations on one model (BIOMD0000000026 + binder on Mp_MAPKK, every published constant the exact decimal
it is written as):
  (1) checks/design_l1/checks/design/prop38.py: the Hopf point by a Krawczyk test on (x, D_T, u, omega); the quotient
      of the characteristic polynomial by z^2 + omega^2 Hurwitz and d Re(lambda)/dD_T enclosed away from 0; all nine
      eigenvalues certified simple and disjoint, the left eigenvalue matched to i*omega; l1 by Kuznetsov's formula in
      two exact rational bases.  Arb balls.
  (2) checks/design/hopf_cert.py (the `design` item): Liu's criterion on another chart, bracket of D_T* of width
      below 1e-20.  Arb balls.
  (3) checks/design_indep/hopf_hkw.py: own reaction list, mpmath at 60 digits, Hopf point by secant, l1 by the
      Hassard-Kazarinoff-Wan normal-form formula in full species coordinates (a different formula).  Not rigorous;
      a cross-check of (1) and (2).
At each point it requires: (1) succeeds in both bases with every certified condition true and the stated sign of l1;
the D_T balls of (1) in both bases overlap the bracket of (2) (enclosure overlap, not digit prefixes); the value of
(3) lies in both D_T enclosures; l1 / ||V q||^2 (basis-independent) has overlapping enclosures in the two bases and
the value of (3) lies in both; the crossing direction of (1) is that of (2); every enclosure lies inside the
interval given by the digits printed in Prop. 3.8.
Planted controls (each must FAIL): --plant kon (kon x 1.01 in (1) only), --plant formula (sign of the h11 term of
Kuznetsov's formula flipped in (1)), --plant binary ((1) with the constants converted through the nearest double,
the conversion behind FINDING_PROP38).  About 1.5 min.  usage: python3 -I design_lyapunov.py [--plant P]"""
import sys, os, io, json, subprocess, contextlib
from fractions import Fraction
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
sys.path.insert(1, os.path.join(ROOT, 'checks', 'design'))
from lib import runinfo as RI
import flint
plant = sys.argv[sys.argv.index('--plant') + 1] if '--plant' in sys.argv else None
W = os.path.join(ROOT, 'out', 'design_l1'); os.makedirs(W, exist_ok=True)
EXP = json.load(open(os.path.join(ROOT, 'expected', 'design_hopf.json')))
LAB = {'headline': 'onset', 'headline-upper': 'upper', 'slow-sub': 'b_onset', 'slow-sub-upper': 'b_restab'}
PTS = {'onset': (1.6e5, 5.66, 9109.9125), 'upper': (1.6e5, 5.66, 9603.4198),
       'b_onset': (1.6e4, 2.395, 6604.1659), 'b_restab': (1.6e4, 2.395, 7653.5621)}
sfx = '_' + plant if plant else ''

# (1)
out1 = os.path.join(W, 'prop38%s.json' % sfx)
env = dict(os.environ, PROP38_OUT=out1)
env.pop('PROP38_CONSTS', None); env.pop('PROP38_PLANT', None)
if plant in ('kon', 'formula'):
    env['PROP38_PLANT'] = plant
if plant == 'binary':
    env['PROP38_CONSTS'] = 'binary'
p = subprocess.run([sys.executable, '-I', os.path.join(ROOT, 'checks', 'design_l1', 'checks', 'design', 'prop38.py')],
                   env=env, capture_output=True, text=True)
RI.log('(1) Krawczyk Hopf point, quotient Hurwitz, transversality, l1 (Kuznetsov) in two bases:')
RI.log(p.stdout.strip()[-3000:]); RI.log(p.stderr.strip()[-800:])
ok = p.returncode == 0 and os.path.exists(out1)
C1 = {LAB[c['label']]: c for c in json.load(open(out1))['cases']} if ok else {}

# (2)
import hopf_cert
os.environ.pop('PROP38_CONSTS', None)
C2 = {}
for nm, (kon, kd, dg) in PTS.items():
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            C2[nm] = hopf_cert.certify(kon, kd, dg, 1e-20, verbose=False)
    except AssertionError as e:
        C2[nm] = {'error': repr(e)}
RI.log('(2) Liu brackets:', {k: (v.get('D_lo'), v.get('D_hi')) for k, v in C2.items()})

# (3)
out3 = os.path.join(W, 'hopf_hkw.json')
p3 = subprocess.run([sys.executable, '-I', os.path.join(ROOT, 'checks', 'design_indep', 'hopf_hkw.py'), out3],
                    capture_output=True, text=True)
RI.log('(3) independent mpmath / HKW:'); RI.log(p3.stdout.strip()[-1500:]); RI.log(p3.stderr.strip()[-500:])
ok &= p3.returncode == 0
C3 = json.load(open(out3)) if p3.returncode == 0 else {}


def hull(lo, hi):
    a, b = lo.mid() - lo.rad(), hi.mid() + hi.rad()
    return flint.arb((a + b) / 2, (b - a) / 2 + (b - a) * flint.arb('1e-30'))


def inside_printed(bl, s):
    f = Fraction(s); u = f + Fraction(1, 10 ** len(s.split('.')[1]))
    return bool(bl > flint.arb(f.numerator) / f.denominator) and bool(bl < flint.arb(u.numerator) / u.denominator)


def contains_value(bl, s):
    """the ball contains the decimal value s (60-digit mpmath value; tolerance 1e-30 relative for its rounding)"""
    f = Fraction(s)
    v = flint.arb(f.numerator) / f.denominator
    return bool(flint.arb(bl.mid(), bl.rad() + abs(v) * flint.arb('1e-30')).contains(v))


flint.ctx.prec = 400
res = {}
for nm in PTS:
    c = C1.get(nm, {}); r, v = c.get('rational', {}), c.get('reversed', {})
    o2 = C2.get(nm, {}); hk = C3.get(nm + '/dec', {})
    chk = {}
    try:
        nd = r.get('nondeg') or {}
        chk['krawczyk_both_bases'] = bool(r.get('hopf_point') and v.get('hopf_point'))
        chk['quotient_hurwitz_simple_pair'] = bool(nd.get('remaining_factor_hurwitz') and nd.get('simple_pair'))
        chk['transversal_positive_state'] = bool(nd.get('transversality') and nd.get('positivity'))
        chk['spectrum_separated'] = bool(r['separation']['ok'] and v['separation']['ok'])
        chk['l1_excludes_0_sign'] = bool(r['l1_excludes_0'] and v['l1_excludes_0']
                                         and r['l1_sign'] == v['l1_sign'] == EXP['l1_sign'][nm])
        Dr, Dv = flint.arb(r['D_T']), flint.arb(v['D_T'])
        B2 = hull(flint.arb(o2['D_lo']), flint.arb(o2['D_hi'])) if o2.get('CERTIFIED_simple_transversal_Hopf') else None
        chk['liu_certified'] = B2 is not None
        chk['D_balls_overlap'] = bool(B2 is not None and Dr.overlaps(B2) and Dv.overlaps(B2) and Dr.overlaps(Dv))
        chk['hkw_D_in_all_enclosures'] = bool(B2 is not None and contains_value(Dr, hk['D']) and contains_value(Dv, hk['D'])
                                              and contains_value(B2, hk['D']))
        Lr, Lv = flint.arb(r['l1_per_q2']), flint.arb(v['l1_per_q2'])
        chk['l1_normalised_overlap'] = bool(Lr.overlaps(Lv))
        chk['hkw_l1_in_both'] = bool(contains_value(Lr, hk['l1_per_q2']) and contains_value(Lv, hk['l1_per_q2']))
        chk['crossing_agrees'] = (nd.get('transversality_sign') == '+') == o2.get('crossing', '').startswith('destab')
        chk['inside_printed'] = bool(inside_printed(Dr, EXP['printed'][nm]) and inside_printed(Dv, EXP['printed'][nm])
                                     and B2 is not None and inside_printed(B2, EXP['printed'][nm]))
    except Exception as e:
        chk['error'] = False; RI.log('exception at %s: %r' % (nm, e))
    good = bool(chk) and all(chk.values())
    ok &= good
    res[nm] = dict(D_T_krawczyk=r.get('D_T'), D_T_liu=[o2.get('D_lo'), o2.get('D_hi')], D_T_hkw=hk.get('D'),
                   l1_rational=r.get('l1'), l1_reversed=v.get('l1'), l1_per_q2=[r.get('l1_per_q2'), v.get('l1_per_q2')],
                   l1_per_q2_hkw=hk.get('l1_per_q2'), dRe_dD=(r.get('nondeg') or {}).get('dRe_lambda_dD'),
                   failed=[k for k, x in chk.items() if not x])
    RI.log(('PASS ' if good else 'FAIL ') + nm, res[nm])
RI.finish(ok, points={k: dict(l1=v['l1_rational'], D_T=v['D_T_krawczyk'], failed=v['failed']) for k, v in res.items()},
          plant=plant)
