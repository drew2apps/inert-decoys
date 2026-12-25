"""Paper II, remark after Thm 4.3: exact numbers of positive steady states in the classes of family (i).

Family (i) is the layer problem of a slow decoy on ME or MpE at the totals (85/4, 16, 6) of Example 2.5: a bound decoy
amount u removes u from the substrate and kinase totals, so the class is S = 85/4 - u, K = 16 - u, P = 6 of the dual
futile cycle with k = (2, 1, 1, 1/4, 1/2, 1/8, 16, 4).  Every positive steady state is (q = Mp, E, F) with
  M = 8 q F / E, Mpp = 2 q E / F, ME = 16 q F, MpE = 4 q E, MppF = 8 q E, MpF = 4 q F   (fluxes balanced),
so K and P are linear in E, F for fixed q: E and F are rational in q, and S = 85/4 - u becomes one polynomial g(q).
The count is the number of real roots q > 0 of g (exact Sturm count, sympy) at which E > 0 and F > 0 (decided by
mpmath interval arithmetic on the isolating intervals, refined to width 1e-40), after checking that g is square-free.
Expected: 3 positive steady states at u = 7, 15/2, 8, 17/2, 43/5 and 1 at u = 0, 6, 87/10, 9, 31/2.
Planted control --plant claim : the expected count at u = 7 replaced by 1 (must FAIL).
usage: python3 -I ss_counts.py [--plant claim]"""
import sys, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
from lib import runinfo as RI
import sympy as sp
import mpmath as mp

EXP = {'0': 1, '6': 1, '7': 3, '15/2': 3, '8': 3, '17/2': 3, '43/5': 3, '87/10': 1, '9': 1, '31/2': 1}
if '--plant' in sys.argv and sys.argv[sys.argv.index('--plant') + 1] == 'claim':
    EXP['7'] = 1
q, u = sp.symbols('q u')
k = [sp.Integer(2), 1, 1, sp.Rational(1, 4), sp.Rational(1, 2), sp.Rational(1, 8), 16, 4]


def model(uv):
    # flux balance: v1 = v2 = v7 = v8 = k7 q F, v3 = .. = v6 = k3 q E
    Ks, Ps, Ss = 16 - uv, sp.Integer(6), sp.Rational(85, 4) - uv
    E, F = sp.symbols('E F')
    a, b = k[6] * q * F, k[2] * q * E
    x = dict(M=a / (k[0] * E), Mp=q, Mpp=b / (k[4] * F), E=E, F=F, ME=a / k[1], MpE=b / k[3], MppF=b / k[5], MpF=a / k[7])
    sol = sp.solve([sp.Eq(x['E'] + x['ME'] + x['MpE'], Ks), sp.Eq(x['F'] + x['MppF'] + x['MpF'], Ps)], [E, F], dict=True)
    assert len(sol) == 1
    Eq_, Fq = sp.together(sol[0][E]), sp.together(sol[0][F])
    S = sum(x[s] for s in ('M', 'Mp', 'Mpp', 'ME', 'MpE', 'MppF', 'MpF'))
    g = sp.numer(sp.together(S.subs({E: Eq_, F: Fq}) - Ss))
    return sp.Poly(sp.expand(g), q), Eq_, Fq


def iv_sign(expr, lo, hi):
    """sign of expr on [lo, hi] (sympy rationals) by outward-rounded interval arithmetic; 0 if undecided"""
    f = sp.lambdify(q, expr, modules=[mp.iv])
    with mp.workprec(400):
        a = (mp.iv.mpf(int(lo.p)) / int(lo.q)).a
        b = (mp.iv.mpf(int(hi.p)) / int(hi.q)).b
        v = f(mp.iv.mpf([a, b]))
    if v.a > 0: return 1
    if v.b < 0: return -1
    return 0


ok, res = True, {}
for us, want in EXP.items():
    uv = sp.Rational(us)
    g, Eq_, Fq = model(uv)
    sqf = sp.degree(sp.gcd(g, g.diff(q)), q) == 0
    n = 0; undecided = 0
    I = g.intervals(eps=sp.Rational(1, 10 ** 40))
    for r in g.real_roots():
        if not r > 0:
            continue
        lo, hi = next((sp.Rational(a_), sp.Rational(b_)) for (a_, b_), m in I if a_ <= r <= b_)
        sE, sF = iv_sign(Eq_, lo, hi), iv_sign(Fq, lo, hi)
        if 0 in (sE, sF): undecided += 1
        elif sE > 0 and sF > 0: n += 1
    good = sqf and undecided == 0 and n == want
    res[us] = dict(count=n, expected=want, degree=g.degree(), squarefree=sqf, undecided=undecided)
    RI.log(('PASS ' if good else 'FAIL ') + 'u = %s: %d positive steady states (g of degree %d)' % (us, n, g.degree()))
    ok &= good
RI.finish(ok, counts=res)
