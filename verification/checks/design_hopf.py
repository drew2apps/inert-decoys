"""Proposition "design": certified Hopf points of the ERK2/MEK1/MKP3 model (BIOMD0000000026) with an inert binder.

For each point (kon, Kd, D_T guess) the certificate (checks/design/hopf_cert.py, 1000-bit Arb) brackets D_T* by the
certified sign of Delta_8, encloses the steady state over the bracket by a Krawczyk step, and checks Liu's criterion:
all coefficients a_i > 0, Hurwitz minors Delta_1..Delta_7 > 0 on the whole bracket, Delta_8 changes sign, and
d Delta_8/dD_T is bounded away from 0; positivity of all 13 concentrations.  So there is exactly one simple
transversal Hopf point in the bracket.  The model takes every published constant as the exact decimal it is written as.
Checks against expected/design_hopf.json, by enclosures (not by digit prefixes): the certified bracket overlaps the
recorded one, it lies inside [printed, printed + 1e-12) for the digits printed in Prop. 3.8, and the crossing
direction is as stated.
  --point onset|upper|b_onset|b_restab   (one point)        --all (the four points)
Planted controls (must FAIL): --plant nohopf : D_T guess 9300 nM, where there is no Hopf point;
--plant binary : the constants converted through the nearest double (the conversion behind FINDING_PROP38): the
bracket is then certified but does not overlap the recorded one.
"""
import sys, os, io, json, contextlib
from fractions import Fraction
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
sys.path.insert(1, os.path.join(ROOT, 'checks', 'design'))
from lib import runinfo as RI
import flint
import hopf_cert
EXP = json.load(open(os.path.join(ROOT, 'expected', 'design_hopf.json')))
PTS = {'onset': (1.6e5, 5.66, 9109.9125), 'upper': (1.6e5, 5.66, 9603.4198),
       'b_onset': (1.6e4, 2.395, 6604.1659), 'b_restab': (1.6e4, 2.395, 7653.5621)}


def hull(lo, hi):
    """ball containing the bracket [lo, hi] (lo, hi balls)"""
    a, b = lo.mid() - lo.rad(), hi.mid() + hi.rad()
    return flint.arb((a + b) / 2, (b - a) / 2 + (b - a) * flint.arb('1e-30'))


def inside_printed(bl, s):
    """the ball lies in [s, s + 10^-(digits after the point))"""
    f = Fraction(s); ulp = Fraction(1, 10 ** len(s.split('.')[1]))
    lo = flint.arb(f.numerator) / f.denominator; hi = flint.arb((f + ulp).numerator) / (f + ulp).denominator
    return bool(bl > lo) and bool(bl < hi)


a = sys.argv[1:]
plant = a[a.index('--plant') + 1] if '--plant' in a else None
if plant == 'binary':
    os.environ['PROP38_CONSTS'] = 'binary'
names = list(PTS) if '--all' in a else [a[a.index('--point') + 1]] if '--point' in a else ['onset']
ok = True; info = {}
for nm in names:
    kon, kd, dg = PTS[nm]
    if plant == 'nohopf':
        dg = 9300.0
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            o = hopf_cert.certify(kon, kd, dg, 1e-20, verbose=False)
    except AssertionError as e:
        o = {'error': 'bracket not certified: %r' % (e,)}
    good = bool(o.get('CERTIFIED_simple_transversal_Hopf'))
    rec = {}
    if good:
        B = hull(flint.arb(o['D_lo']), flint.arb(o['D_hi']))
        Bx = hull(*[flint.arb(v) for v in EXP['liu_bracket'][nm]])
        rec = dict(overlaps_recorded=bool(B.overlaps(Bx)), inside_printed=inside_printed(B, EXP['printed'][nm]),
                   crossing_as_stated=o.get('crossing', '').startswith(EXP['crossing'][nm]))
        good = all(rec.values())
    ok &= good
    info[nm] = dict(D_lo=o.get('D_lo'), D_hi=o.get('D_hi'), certified=o.get('CERTIFIED_simple_transversal_Hopf'),
                    crossing=o.get('crossing'), error=o.get('error'), **rec)
    RI.log(('PASS ' if good else 'FAIL ') + nm, info[nm])
RI.finish(ok, points=info, plant=plant)
