"""Prop. BT: the double zero of Example main with the decoy on MpE is a nondegenerate Bogdanov-Takens point.
Exact (sympy rationals), from the reaction list with the binder MpE + Z <-> MpEZ (checks/bt/double_zero_example.json):
  - Example 2.5: p0 = -19, r0 = 19/2 (X = MpE), W = 13357/2, (alpha0, beta0) = (2/37, 1/37), its realisation, r0 < 0 for ME, totals;
  - the reduced Jacobian on the 7-dimensional class has a double zero with a one-dimensional kernel (checks/bt/bt.py),
    and the other five roots are Hurwitz-stable (all Hurwitz determinants of the quotient positive);
  - normal-form coefficients a, b (Kuznetsov's formulas with the Jordan chain) at kon = 1/148: a/b = -38747308/1829692085;
  - with the decoy realised by kon in (0, beta0/x_X) at fixed (alpha0, beta0) = (2/37, 1/37) (z = alpha0/kon,
    koff = beta0 - kon x_X), a and b are computed with kon a symbol: both are affine in kon and ab < 0 on the whole
    interval;
  - second implementation (checks/bt/bt_check2.py: other basis of the stoichiometric subspace, second derivatives by
    exact differences): the same b and sign(ab) = -1.
Planted control --plant koff: koff = 1/37 instead of 1/74 (no double zero; must FAIL).
usage: python3 -I bt_point.py [--plant koff]"""
import sys, os, json, subprocess
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
BT = os.path.join(ROOT, 'checks', 'bt'); sys.path.insert(0, BT)
import sympy as sp
from lib import runinfo as RI
import bt
plant = sys.argv[sys.argv.index('--plant') + 1] if '--plant' in sys.argv else None
e = json.load(open(os.path.join(BT, 'double_zero_example.json')))
if plant == 'koff':
    e['k'][9] = '1/37'
ok = True
def check(name, cond):
    global ok
    ok = ok and bool(cond); RI.log(('PASS ' if cond else 'FAIL ') + name)
def hurwitz_stable(cf):          # cf: coefficients of a monic real polynomial, highest degree first
    n = len(cf) - 1
    c = [sp.Rational(x) for x in cf]
    H = sp.Matrix(n, n, lambda i, j: c[2 * (j + 1) - (i + 1)] if 0 <= 2 * (j + 1) - (i + 1) <= n else 0)
    return all(x > 0 for x in c) and all(H[:k, :k].det() > 0 for k in range(1, n + 1))
def example_numbers():
    # Example 2.5: core p, clamped r (X = MpE and X = ME), W, the double-zero binder, the realisation and the totals
    sp9, rx9 = e['species'][:9], e['reactions'][:8]
    dc = bt.build(sp9, rx9, e['k'][:8], e['x'][:9])
    J = dc['J']; lmb = sp.Symbol('lmb')
    def red(M):
        cp = sp.Poly(M.charpoly(lmb).as_expr(), lmb).all_coeffs()[::-1]
        z = 0
        while cp[z] == 0: z += 1
        return cp[z:]
    p = red(J)
    def clamp(X):
        M = J.copy(); M[:, sp9.index(X)] = sp.zeros(9, 1); return red(M)
    rM, rE = clamp('MpE'), clamp('ME')
    W = p[1] * rM[0] - p[0] * rM[1]; al0, be0 = p[0] ** 2 / W, -p[0] * rM[0] / W
    xs = [sp.Rational(v) for v in e['x']]; kon = sp.Rational(e['k'][8]); koff = sp.Rational(e['k'][9])
    tot = (sum(xs[i] for i in (0, 1, 2, 5, 6, 7, 8)) + xs[10], xs[3] + xs[5] + xs[6] + xs[10], xs[4] + xs[7] + xs[8])
    RI.log('p0 %s, r0(MpE) %s, W %s, (alpha0, beta0) = (%s, %s), r0(ME) %s, totals %s' % (p[0], rM[0], W, al0, be0, rE[0], tot))
    return (p[0] == -19 and rM[0] == sp.Rational(19, 2) and W == sp.Rational(13357, 2) and (al0, be0) == (sp.Rational(2, 37), sp.Rational(1, 37))
            and rE[0] < 0 and kon * xs[9] == al0 and kon * xs[6] + koff == be0 and xs[9] + xs[10] == 16 and koff / kon == 2
            and tot == (sp.Rational(85, 4), 16, 6))
try:
    check('Example 2.5: p0 = -19, r0(MpE) = 19/2, W = 13357/2, (alpha0, beta0) = (2/37, 1/37) realised by Z_tot = 16, x_XZ = 8, '
          '(kon, koff) = (1/148, 1/74), K_d = 2; r0(ME) < 0; totals (85/4, 16, 6)', example_numbers())
    d = bt.build(e['species'], e['reactions'], e['k'], e['x'])
    a, b, oth = bt.bt(d)
    RI.log('a =', a, ' b =', b)
    check('a/b = -38747308/1829692085 at kon = 1/148', sp.Rational(a) / sp.Rational(b) == sp.Rational(-38747308, 1829692085))
    l = sp.Symbol('l'); op = sp.Poly(oth.as_expr(), oth.gens[0])
    lc = op.LC(); check('the other five roots are Hurwitz-stable (exact Hurwitz determinants)', op.degree() == 5 and hurwitz_stable([x / lc for x in op.all_coeffs()]))
    kon = sp.Symbol('kon', positive=True)
    al, be, xX = sp.Rational(2, 37), sp.Rational(1, 37), sp.Integer(2)
    ks = [sp.Rational(v) for v in e['k'][:8]] + [kon, be - kon * xX]
    xs = [sp.Rational(v) for v in e['x'][:9]] + [al / kon, al * xX / (be - kon * xX)]
    orig = bt.sp.Rational
    bt.sp.Rational = lambda v: v if isinstance(v, sp.Basic) else orig(v)
    try:
        ds = bt.build(e['species'], e['reactions'], ks, xs)
    finally:
        bt.sp.Rational = orig
    ak, bk, _ = bt.bt(ds)
    ak, bk = sp.factor(sp.simplify(ak)), sp.factor(sp.simplify(bk))
    RI.log('a(kon) =', ak, '  b(kon) =', bk)
    aff = sp.diff(ak, kon, 2) == 0 and sp.diff(bk, kon, 2) == 0 and ak.free_symbols <= {kon} and bk.free_symbols <= {kon}
    check('a, b affine in kon at fixed (alpha0, beta0)', aff)
    ends = [sp.Integer(0), be / xX]
    sa = [sp.sign(ak.subs(kon, t)) for t in ends]; sb = [sp.sign(bk.subs(kon, t)) for t in ends]
    # affine: the sign on the open interval is constant iff the end values are not of strictly opposite sign and not both 0
    const_a = sa[0] * sa[1] >= 0 and (sa[0] != 0 or sa[1] != 0); const_b = sb[0] * sb[1] >= 0 and (sb[0] != 0 or sb[1] != 0)
    sgn = (max(sa, key=abs)) * (max(sb, key=abs))
    check('ab < 0 for every admissible kon in (0, beta0/x_X) = (0, 1/74)', aff and const_a and const_b and sgn < 0)
    check('a(1/148), b(1/148) equal the values at the example', sp.simplify(ak.subs(kon, sp.Rational(1, 148)) - a) == 0 and sp.simplify(bk.subs(kon, sp.Rational(1, 148)) - b) == 0)
except AssertionError as ex:
    check('double zero / Jordan chain at the example (%s)' % ex, False)
if ok:
    p = subprocess.run([sys.executable, '-I', os.path.join(BT, 'bt_check2.py'), os.path.join(BT, 'double_zero_example.json')], capture_output=True, text=True)
    RI.log(p.stdout.strip())
    check('second implementation: b = -1829692085/259929687889 and sign(ab) = -1', p.returncode == 0 and 'b = -1829692085/259929687889' in p.stdout and 'sign(ab) = -1' in p.stdout)
RI.finish(ok, plant=plant)
