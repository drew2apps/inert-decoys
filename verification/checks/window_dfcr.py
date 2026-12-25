"""DFC_R window inequality: Lemma affb (structure and hypothesis (a)) and the end certificates of Prop. transR.

Binding-flux variables b1 = c0 + c2, b2 = c1 + c3, b3 = c1 + c4, b4 = c0 + c5 (r_k, D_k from builder 1 rewritten in
them).  Dh_k = D_k / b1, R1_k = coefficient of b1 in r_k, R0_k = r_k at b1 = 0, N0p = (Dh_{k+1} - R0_k)/c0 (k < 5),
N0p_5 = -R0_5 / c0, M0 = R1 - N0p.  Positivity statements are coefficientwise in c0..c5 (b -> c expanded).
  Lemma affb (structure): every D_k is divisible by b1 and Dh_k is free of b1 (so z0 = Dh4/Dh2 depends on neither b1
      nor c2); every r_k is affine in b1; so What = D Do-hat - x varpi-hat B_r is affine in b1.
  coefficientwise facts used with the two certificates: H3(R1) = R1_2 R1_3 R1_4 - R1_1 R1_4^2 - R1_2^2 R1_5 (104,450
      terms), Dh3 R1_2 - 2 R1_4 (1,899), n1 Dh4 - Dh2 n3 (1,347), Dh3 n1 - 2 n3 (1,022), r2 and r4 at b1 = 0 (104, 156),
      H3-hat = Dh2 Dh3 Dh4 - Dh4^2 - Dh2^2 Dh5 (49,380): no negative coefficient;
  Prop. transR, ends (Lemma M3; certs/dfcr/transR_ends_M3.json):  -Dh2^2 R1e(z0) = sigma0 + sigma1 V3,
      R1e(x) = R1_1 x^2 - R1_3 x + R1_5, V3 = R1_3 Dh2 - 2 R1_1 Dh4; sigma1 has 78 terms >= 0, den*sigma0 has 81,180
      terms, none negative;
  Lemma affb(a) (Lemma RE(c0); certs/dfcr/affb_a_REc0.json): on c2 = 0, with GB0 = Dh2^2 B_r(z0) and G2 = 2 m3 - Dh3 m1,
      -m1^2 Do-hat(zM) = sigma0 + sigma1 GB0 + sigma2 G2; multipliers 17 and 735 terms >= 0, den*sigma0 412,093 terms,
      none negative;  GB0 = -H3hat + c0 Dh2 (m3 Dh2 - m1 Dh4) is checked as an identity.
Planted controls (must FAIL): --plant gate3 (V3 raised by c0^3 hE^4), --plant gateB (GB0 raised by c0^2 hE^6).
usage: python3 -I window_dfcr.py [--plant gate3|gateB]"""
import sys, os, json, math
from fractions import Fraction as Fr
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
import flint
from lib import builder, runinfo as RI
plant = sys.argv[sys.argv.index('--plant') + 1] if '--plant' in sys.argv else None
ok = True


def check(name, cond, **kw):
    global ok
    ok = ok and bool(cond); RI.log(('PASS ' if cond else 'FAIL ') + name + (' %s' % kw if kw else ''))


_ctx, _nm, _r, _D = builder.build('DFC_R')
CN = list(_nm)
assert CN[:6] == ['c0', 'c1', 'c2', 'c3', 'c4', 'c5']
BN = ['c0', 'c1', 'b1', 'b2', 'b3', 'b4'] + CN[6:]
bx = flint.fmpz_mpoly_ctx.get(tuple(BN), 'lex'); bg = dict(zip(BN, bx.gens()))
cx = flint.fmpz_mpoly_ctx.get(tuple(CN), 'deglex'); cg = cx.gens()
B2C = [cg[0], cg[1], cg[0] + cg[2], cg[1] + cg[3], cg[1] + cg[4], cg[0] + cg[5]] + list(cg[6:])
C2B = [bg['c0'], bg['c1'], bg['b1'] - bg['c0'], bg['b2'] - bg['c1'], bg['b3'] - bg['c1'], bg['b4'] - bg['c0']] + [bg[n] for n in CN[6:]]
r = [p.compose(*C2B, ctx=bx) for p in _r]; D = [p.compose(*C2B, ctx=bx) for p in _D]
toc = lambda p: p.compose(*B2C, ctx=cx)
check('the b-variable forms map back to builder 1', all(toc(a) == _r[k].compose(*cx.gens(), ctx=cx) for k, a in enumerate(r)))
b1, c0 = bg['b1'], bg['c0']
one = bx.from_dict({}) + 1


def deg(p, v):
    return p.degrees()[BN.index(v)] if not p.is_zero() else -1


def coef1(p, v):            # coefficient of v^1 (p affine in v)
    return p.derivative(v).subs({v: 0})


Dh = [None, one]
for k in range(2, 6):
    q, rem = divmod(D[k], b1); assert rem.is_zero(); Dh.append(q)
check('Lemma affb: D_1..D_6 divisible by b1, Dh_k free of b1 (z0 = Dh4/Dh2 independent of b1 and c2)',
      all(divmod(D[k], b1)[1].is_zero() for k in range(1, 7)) and all(deg(Dh[k], 'b1') <= 0 for k in range(2, 6)) and D[1] == b1)
check('Lemma affb: r_1..r_6 affine in b1 (so What = D Do-hat - x varpi-hat B_r is affine in b1)', all(deg(r[k], 'b1') <= 1 for k in range(1, 7)))
R1 = [coef1(r[k], 'b1') for k in range(1, 6)]                          # R1[0..4] = R1_1..R1_5
R0 = [one] + [r[k].subs({'b1': 0}) for k in range(1, 6)]
Dh1 = [one] + [Dh[k] for k in range(2, 6)]                            # s^4..s^0
N0 = [Dh1[k] - R0[k] for k in range(1, 5)] + [-R0[5]]
N0p = []
for p in N0:
    q, rem = divmod(p, c0); assert rem.is_zero(); N0p.append(q)
M0 = [R1[k] - N0p[k] for k in range(5)]
n, m = N0p, M0


def coefw(name, p, exp):
    pc = toc(p); neg = sum(1 for x in pc.coeffs() if x < 0)
    check('%s: %d c-terms, none negative (expected %d)' % (name, len(pc), exp), neg == 0 and len(pc) == exp)


coefw('H3(R1) = R1_2 R1_3 R1_4 - R1_1 R1_4^2 - R1_2^2 R1_5', R1[1] * R1[2] * R1[3] - R1[0] * R1[3] * R1[3] - R1[1] * R1[1] * R1[4], 104450)
coefw('Dh3 R1_2 - 2 R1_4  (z1 < Dh3/2)', Dh[3] * R1[1] - 2 * R1[3], 1899)
coefw('n1 Dh4 - Dh2 n3', n[1] * Dh[4] - Dh[2] * n[3], 1347)
coefw('Dh3 n1 - 2 n3', Dh[3] * n[1] - 2 * n[3], 1022)
coefw('r2 at b1 = 0: Dh3 - c0 n1', Dh[3] - c0 * n[1], 104)
coefw('r4 at b1 = 0: Dh5 - c0 n3', Dh[5] - c0 * n[3], 156)
H3h = Dh[2] * Dh[3] * Dh[4] - Dh[4] * Dh[4] - Dh[2] * Dh[2] * Dh[5]
coefw('H3-hat = Dh2 Dh3 Dh4 - Dh4^2 - Dh2^2 Dh5', H3h, 49380)


def dd(p):
    return {tuple(int(e) for e in mm): int(cc) for mm, cc in toc(p).to_dict().items()}


def verify(name, P, Gs, sol):
    den = 1
    for s in sol:
        for v in s.values():
            den = den * v.denominator // math.gcd(den, v.denominator)
    pos = all(v >= 0 for s in sol for v in s.values())
    S0 = den * cx.from_dict(P)
    for G, s in zip(Gs, sol):
        S0 = S0 - cx.from_dict({k: int(v * den) for k, v in s.items()}) * cx.from_dict(G)
    neg = sum(1 for x in S0.coeffs() if x < 0)
    RI.log('%s: multipliers %s terms, all >= 0: %s; den*sigma0 %d terms, %d negative' % (name, [len(s) for s in sol], pos, len(S0), neg))
    return pos and neg == 0, len(S0), [len(s) for s in sol]


def load(fn):
    c = json.load(open(os.path.join(ROOT, 'certs', 'dfcr', fn)))
    assert c['variables'] == CN
    return [{tuple(k): Fr(int(a), int(b)) for k, a, b in s} for s in c['sigmas']]


# Prop. transR ends (Lemma M3)
P = dd(-(R1[0] * Dh[4] * Dh[4] - R1[2] * Dh[2] * Dh[4] + R1[4] * Dh[2] * Dh[2]))
G = dd(R1[2] * Dh[2] - 2 * R1[0] * Dh[4])
if plant == 'gate3':
    k0 = tuple([3] + [0] * 7 + [4] + [0] * 5); G[k0] = G.get(k0, 0) + 1
good, nS0, ns = verify('Prop. transR ends', P, [G], load('transR_ends_M3.json'))
check('Prop. transR ends: -Dh2^2 R1e(z0) = sigma0 + sigma1 V3 (78 multiplier terms, 81,180 terms in sigma0)', good and nS0 == 81180 and ns == [78])
# Lemma affb(a) (RE(c0)), on the face c2 = 0
GB0 = -H3h + c0 * Dh[2] * (m[3] * Dh[2] - m[1] * Dh[4])
check('identity: GB0 = Dh2^2 B_r(z0) on c2 = 0, i.e. -H3hat + c0 Dh2 (m3 Dh2 - m1 Dh4) = Dh4^2 - (Dh3 + c0 m1) Dh2 Dh4 + (Dh5 + c0 m3) Dh2^2',
      GB0 - (Dh[4] * Dh[4] - (Dh[3] + c0 * m[1]) * Dh[2] * Dh[4] + (Dh[5] + c0 * m[3]) * Dh[2] * Dh[2]) == 0)
check('r2 and r4 on c2 = 0 (b1 = c0) are Dh3 + c0 m1 and Dh5 + c0 m3',
      r[2].subs({'b1': 0}) + 0 == r[2].subs({'b1': 0}) and toc((Dh[3] + c0 * m[1]) - (R0[2] + c0 * R1[1])).is_zero() and
      toc((Dh[5] + c0 * m[3]) - (R0[4] + c0 * R1[3])).is_zero())
Pd = dd(-(m[3] * m[3] - Dh[3] * m[1] * m[3] + Dh[5] * m[1] * m[1])); G1d = dd(GB0); G2d = dd(2 * m[3] - Dh[3] * m[1])
if plant == 'gateB':
    k1 = tuple([2] + [0] * 7 + [6] + [0] * 5); G1d[k1] = G1d.get(k1, 0) + 1
good, nS0, ns = verify('Lemma affb(a)', Pd, [G1d, G2d], load('affb_a_REc0.json'))
check('Lemma affb(a): -m1^2 Do-hat(zM) = sigma0 + sigma1 GB0 + sigma2 G2 (17 and 735 multiplier terms, 412,093 terms in sigma0)',
      good and nS0 == 412093 and ns == [17, 735])
RI.finish(ok, plant=plant)
