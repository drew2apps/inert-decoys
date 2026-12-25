"""Theorem nohopf (no positive steady state of any of the 16 binding variants has a nonzero purely imaginary eigenvalue):
the computational inputs, in the polynomial chart of the paper's Appendix A (14 variables a, b4, b10, c, sigma (= s),
tau (= r), u3, v6, x9, y12, R1..R4; R_i = 0 is the variant with binding step i irreversible).

  (1) symbolic (sympy): Hurwitz minors H2..H5 equal the recursive formulas, identities (H25) and (H5) with
      c5 = P5 - N5, c6 = P6 - N6, and the root relations Delta5 = 0, Delta3 w^2 = c5 Delta2 - c1^2 c6 at g(i w) = 0;
  (2) the characteristic polynomial of DFC_R in Vassena's 16 symbols from the 12 reactions (fraction-free Bareiss,
      checks/nohopf/core.py), substituted into the chart;
  (3) c1..c4, P5, P6, N5, N6, N6 P5 - N5 P6, Delta2 (1,266 terms), Delta3 (88,721), Delta4 (3,961,080), B2+ (1,851,346):
      no negative coefficient and a term free of R1..R4;
  (3b) 8 random exact steady states: the chart polynomials equal the characteristic polynomial of the numeric
      Jacobian built from rate constants and concentrations (independent of (2));
  (4) T = P5 Delta4 - P6 B1 - N5 B2+ formed slice by slice in the exponents of (b4, b10) (memory below 1.5 GB):
      79,847,380 terms, 666 negative, every negative monomial is one of the certificate's (certs/nohopf/T_squares.json:
      666 rows k x^w (x^dp - x^dm)^2), and R = 2T - S has no negative coefficient on the monomials of S (elsewhere
      R = 2T); R has a positive term free of R1..R4; T at R1 = .. = R4 = 0 (the DFC face) has 851,372 terms.
Planted controls (must FAIL): --plant row (one certificate row removed), --plant rate (the catalytic symbol u3 of the
first complex dropped from the Jacobian, i.e. a typo in the reaction list).
Estimates: about 3 minutes, 1.2 GB.  usage: python3 -I nohopf_T.py [--plant row|rate]"""
import sys, os, json
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'checks', 'nohopf'))
import flint, sympy as sp
from lib import runinfo as RI
import core
plant = sys.argv[sys.argv.index('--plant') + 1] if '--plant' in sys.argv else None
ok = True


def check(name, cond):
    global ok
    ok = ok and bool(cond)
    RI.log(('PASS ' if cond else 'FAIL ') + name)


# ---- (1) generic algebra
c = sp.symbols('c0:7'); P5s, N5s, P6s, N6s = sp.symbols('P5 N5 P6 N6')
def Hk(k):
    M = sp.Matrix(6, 6, lambda i, j: c[2 * (j + 1) - (i + 1)] if 0 <= 2 * (j + 1) - (i + 1) <= 6 else 0)
    return sp.expand(M[:k, :k].det())
c0, c1, c2, c3, c4, c5, c6 = c
D2 = c1 * c2 - c0 * c3; D3 = c3 * D2 - c1 ** 2 * c4 + c0 * c1 * c5
D4 = c4 * (D3 - c0 * c1 * c5) - c5 * (c2 * D2 - 2 * c0 * c1 * c4) - c0 ** 2 * c5 ** 2 + c1 * c6 * D2
B1 = c3 * D3 - c1 * c5 * D2 + c1 ** 3 * c6
D5 = c5 * D4 - c6 * B1
check('Hurwitz minors H2..H5 equal the recursive formulas', all(sp.expand(Hk(k) - e) == 0 for k, e in ((2, D2), (3, D3), (4, D4), (5, D5))))
B2 = P5s * (c2 * D2 - 2 * c0 * c1 * c4 + c0 ** 2 * (P5s + c5)) - c1 * P6s * (c1 * c2 - 2 * c0 * c3)
T = P5s * D4 - P6s * B1 - N5s * B2
sub = {c5: P5s - N5s, c6: P6s - N6s}
check('identity (H5): P6 Delta5 = (N6 P5 - N5 P6) Delta4 + c6 (T + N5 B2+)',
      sp.expand((P6s * D5).subs(sub) - ((N6s * P5s - N5s * P6s) * D4 + c6 * (T + N5s * B2)).subs(sub)) == 0)
check('identity (H25): Delta2 Delta5 = (c5 Delta2 - c1^2 c6) Delta4 - c6 Delta3^2', sp.expand(D2 * D5 - ((c5 * D2 - c1 ** 2 * c6) * D4 - c6 * D3 ** 2)) == 0)
W = sp.Symbol('W'); rs = {c0: 1, c5: c3 * W - c1 * W ** 2, c6: W ** 3 - c2 * W ** 2 + c4 * W}
check('root relations at g(i w) = 0: Delta5 = 0 and Delta3 w^2 = c5 Delta2 - c1^2 c6',
      sp.expand(D5.subs(rs)) == 0 and sp.expand((D3 * W - (c5 * D2 - c1 ** 2 * c6)).subs(rs)) == 0)
del D2, D3, D4, B1, D5, B2, T

# ---- (2) characteristic polynomial and chart
if plant == 'rate':
    core_src = open(os.path.join(ROOT, 'checks', 'nohopf', 'core.py')).read().replace("(['U'],['B','E'],{'U':'u3'})", "(['U'],['B','E'],{})")
    ns = {'__name__': 'core_planted'}; exec(compile(core_src, 'core_planted', 'exec'), ns); build_c = ns['build_c']
else:
    build_c = core.build_c
nn, ctx, cs, P5, P6, c_p, P5p, P6p = build_c(verbose=False)
RI.log('chart variables', nn)
pc0, pc1, pc2, pc3, pc4, pc5, pc6 = cs
check('c0 = 1', pc0 == 1)
N5 = P5 - pc5; N6 = P6 - pc6


def allpos(name, P, exp=None):
    n = len(P); neg = sum(1 for x in P.coeffs() if x < 0)
    good = neg == 0 and n > 0 and not P.subs({'R1': 0, 'R2': 0, 'R3': 0, 'R4': 0}).is_zero() and (exp is None or n == exp)
    check('%s: %d terms, %d negative, a term free of R1..R4%s' % (name, n, neg, '' if exp is None else ' (expected %d)' % exp), good)
    return P


for nm_, P in (('N5', N5), ('N6', N6), ('P5', P5), ('P6', P6), ('c1', pc1), ('c2', pc2), ('c3', pc3), ('c4', pc4)):
    allpos(nm_, P)
allpos('N6 P5 - N5 P6', N6 * P5 - N5 * P6, 4812)
d2 = allpos('Delta2', pc1 * pc2 - pc3, 1266)
d3 = allpos('Delta3', pc3 * d2 - pc1 ** 2 * pc4 + pc1 * pc5, 88721)
d4 = allpos('Delta4', pc4 * (d3 - pc1 * pc5) - pc5 * (pc2 * d2 - 2 * pc1 * pc4) - pc5 ** 2 + pc1 * pc6 * d2, 3961080)
b1 = pc3 * d3 - pc1 * pc5 * d2 + pc1 ** 3 * pc6
b2 = allpos('B2+', P5 * (pc2 * d2 - 2 * pc1 * pc4 + P5 + pc5) - pc1 * P6 * (pc1 * pc2 - 2 * pc3), 1851346)
del d2, d3

import num
bad, nc6, nstab, mr = num.run(8, nn, ctx, cs, P5, P6)
check('8 random exact steady states (some on irreversible faces): chart polynomials equal the characteristic polynomial '
      'of the numeric Jacobian, T, Delta2..Delta4, B2+ > 0 (c6 > 0 at %d of them, all with Delta5 > 0)' % nc6, bad == 0 and nc6 == nstab)
if not ok:
    RI.finish(False, stage='inputs', plant=plant)
# ---- (4) T by (b4, b10)-slices
VS = ('b4', 'b10'); IV = [nn.index(v) for v in VS]


def slices1(P, var):
    gv = ctx.gens()[nn.index(var)]; out = []
    while not P.is_zero():
        P0 = P.subs({var: 0}); out.append(P0)
        q, rem = divmod(P - P0, gv); assert rem.is_zero(); P = q
    return out


def slices(P):
    """{(j4, j10): part of P of b4-degree j4 and b10-degree j10, with b4, b10 removed}"""
    out = {}
    for j4, P4 in enumerate(slices1(P, 'b4')):
        for j10, P10 in enumerate(slices1(P4, 'b10')):
            if not P10.is_zero():
                out[(j4, j10)] = P10
    return out


FA = [(1, slices(P5), slices(d4)), (-1, slices(P6), slices(b1)), (-1, slices(N5), slices(b2))]
del d4, b1, b2
targets = sorted({(a[0] + b[0], a[1] + b[1]) for _, f, h in FA for a in f for b in h})
RI.log('T in %d slices over (b4, b10)' % len(targets))
cert = json.load(open(os.path.join(ROOT, 'certs', 'nohopf', 'T_squares.json')))
assert tuple(cert['vars']) == tuple(nn)
rows = cert['rows'][1:] if plant == 'row' else cert['rows']
def mono(e): return ctx.from_dict({tuple(e): 1})
Sp = ctx.from_dict({})
for r in rows:
    assert r['k'] > 0 and r['dp'] != r['dm']
    Sp += r['k'] * mono(r['w']) * (mono(r['dp']) - mono(r['dm'])) ** 2
Smon = {tuple(int(x) for x in m): int(cf) for m, cf in zip(Sp.monoms(), Sp.coeffs())}
Sneg = sum(1 for v in Smon.values() if v < 0)
nT = n0 = mx = 0; negs = set(); badR = 0; free = False
for key in targets:
    Tj = ctx.from_dict({})
    for sg, f, h in FA:
        for a, fa in f.items():
            b = (key[0] - a[0], key[1] - a[1])
            if b in h:
                Tj += sg * fa * h[b]
    nT += len(Tj)
    cf = Tj.coeffs()
    for idx in [i for i, x in enumerate(cf) if x < 0]:
        m = [int(x) for x in Tj.monomial(idx)]; m[IV[0]], m[IV[1]] = key; negs.add(tuple(m))
    mx = max(mx, len(cf)); del cf
    for m, sv in Smon.items():
        if tuple(m[i] for i in IV) == key:
            mm = list(m); mm[IV[0]] = mm[IV[1]] = 0
            if 2 * int(Tj[tuple(mm)]) - sv < 0:
                badR += 1
    T0 = Tj.subs({'R1': 0, 'R2': 0, 'R3': 0, 'R4': 0}); n0 += len(T0)
    if not free:
        for m, cf in zip(T0.monoms(), T0.coeffs()):
            mm = [int(x) for x in m]; mm[IV[0]], mm[IV[1]] = key
            if cf > 0 and tuple(mm) not in Smon:
                free = True; break
    del Tj, T0
RI.log('T: %d terms, %d negative, %d terms at R = 0; largest slice %d terms' % (nT, len(negs), n0, mx))
check('T has 79,847,380 terms, 666 of them negative', nT == 79847380 and len(negs) == 666)
check('T at R1 = .. = R4 = 0 (the DFC face) has 851,372 terms', n0 == 851372)
check('every negative monomial of T is a monomial of the certificate (%d rows)' % len(rows), negs <= set(Smon))
check('R = 2T - S has no negative coefficient', badR == 0 and negs <= set(Smon))
check('R has a positive term free of R1..R4 (so T > 0 on every variant)', free)
RI.finish(ok, T_terms=nT, T_negative=len(negs), T_face_terms=n0, rows=len(rows), plant=plant)
