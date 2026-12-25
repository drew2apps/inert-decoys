"""Face pieces Q3 and U2' of condition (O3) for DFC_R, on the face c2 = 0 with c3, c4, c5 > 0.

Variables c0, c1, c3, c4, c5, hMp, ..., hMpF.  On c2 = 0, b1 = c0 and D_k = c0 Dh_k.  With
  P(x) = D(x) Do(x) - x ph(x) Br(x),  D = r1 x^2 - r3 x + r5,  Do = x^2 - Dh3 x + Dh5,  ph = Dh2 x - Dh4,  Br = x^2 - r2 x + r4,
  Q(y) = Dh2^4 P(z + y/Dh2) (z = Dh4/Dh2),  G = Dh4^2 - r2 Dh2 Dh4 + r4 Dh2^2,  Gv = r2 Dh2 - 2 Dh4,
  T0b = (r4 - Dh5) Dh2 - (r2 - Dh3) Dh4,  U2' = Q2 + Gv Q3,
the certificate (certs/dfcr/NAME.json) gives M*T = S_G*G + S_T0b*T0b + S0; S0 is formed exactly and must have no
negative coefficient (expected 469,836 terms for Q3 and 955,786 for U2').  The target is also compared with
builder 2 (numeric mod p) at 3 random points per prime.
Planted controls: target (target lowered by 1 at one monomial: must create a negative coefficient, Q3 only),
dropgate (S_G removed), bumpM (one M coefficient + 10^9).
usage: python3 -I face_certificates_dfcr.py q3_c2zero|u2p_c2zero [--plant P]
"""
import sys, os, json, random
from math import comb
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
import flint
from lib import builder, builder2_modp as B2, runinfo as RI
from lib.polyeval import eval_flint_mod, PRIMES
name = sys.argv[1]
plant = sys.argv[sys.argv.index('--plant') + 1] if '--plant' in sys.argv else None
W = json.load(open(os.path.join(ROOT, 'certs', 'dfcr', name + '.json')))
VN = W['variables']
ctx15, n15, r15, D15 = builder.build('DFC_R')
cx = flint.fmpz_mpoly_ctx.get(tuple(VN), 'lex'); g = dict(zip(VN, cx.gens()))
keep = [n15.index(n) for n in VN]; i_c2 = n15.index('c2')


def toface(p):
    return cx.from_dict({tuple(int(m[i]) for i in keep): int(c) for m, c in p.to_dict().items() if not m[i_c2]})


r = [toface(p) for p in r15]; D = [toface(p) for p in D15]
c0 = g['c0']; Dh = [None]
for k in range(1, 7):
    q, rem = divmod(D[k], c0); assert rem.is_zero(); Dh.append(q)
r1, r2, r3, r4, r5 = r[1:6]; Dh2, Dh3, Dh4, Dh5 = Dh[2:6]
ONE = cx.from_dict({tuple([0] * len(VN)): 1}); ZERO = cx.from_dict({})


def pmul(a, b):
    out = [ZERO] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            out[i + j] = out[i + j] + u * v
    return out


A1 = pmul([r5, -r3, r1], [Dh5, -Dh3, ONE]); A2 = pmul(pmul([ZERO, ONE], [-Dh4, Dh2]), [r4, -r2, ONE])
p = [A1[j] - A2[j] for j in range(5)]
Q = [None]
for k in (1, 2, 3, 4):
    s = ZERO
    for j in range(k, 5):
        s = s + comb(j, k) * p[j] * Dh4 ** (j - k) * Dh2 ** (4 - j)
    Q.append(s)
G = Dh4 * Dh4 - r2 * Dh2 * Dh4 + r4 * Dh2 * Dh2; Gv = r2 * Dh2 - 2 * Dh4
T0b = (r4 - Dh5) * Dh2 - (r2 - Dh3) * Dh4
TG = {'Q3': Q[3], 'U2p': Q[2] + Gv * Q[3]}
tgt = TG[W['target']]
RI.log('target %s: %d terms; Q4 == r1 - Dh2: %s' % (W['target'], len(tgt), Q[4] == r1 - Dh2))
# builder-2 cross-check of the target at random points (c2 = 0)
rng = random.Random(15); xok = True
for pr in PRIMES:
    for _ in range(3):
        xs = {n: rng.randrange(1, pr) for n in VN}
        c = [xs['c0'], xs['c1'], 0, xs['c3'], xs['c4'], xs['c5']]
        rv, Dv = B2.rD_mod('DFC_R', c, [xs[n] for n in VN[5:]], pr)
        inv = pow(xs['c0'], pr - 2, pr); dh = [None] + [Dv[k] * inv % pr for k in range(1, 7)]
        pv = [(a - b) % pr for a, b in zip(
            [rv[5] * dh[5] % pr, (-rv[5] * dh[3] - rv[3] * dh[5]) % pr, (rv[5] + rv[3] * dh[3] + rv[1] * dh[5]) % pr,
             (-rv[3] - rv[1] * dh[3]) % pr, rv[1]],
            [0, -dh[4] * rv[4] % pr, (dh[2] * rv[4] + dh[4] * rv[2]) % pr, (-dh[2] * rv[2] - dh[4]) % pr, dh[2]])]
        qv = [sum(comb(j, k) * pv[j] * pow(dh[4], j - k, pr) * pow(dh[2], 4 - j, pr) for j in range(k, 5)) % pr for k in range(5)]
        gv = (rv[2] * dh[2] - 2 * dh[4]) % pr
        want = qv[3] if W['target'] == 'Q3' else (qv[2] + gv * qv[3]) % pr
        xok &= eval_flint_mod(tgt, [xs[n] for n in VN], pr) == want
RI.log('target agrees with builder 2 at 9 points mod p:', xok)
M = cx.from_dict({tuple(int(x) for x in k.split(',')): int(v) for k, v in W['M'].items()})
S = {k: cx.from_dict({tuple(int(x) for x in kk.split(',')): int(vv) for kk, vv in v.items()}) for k, v in W['S'].items()}
gates = {'G': G, 'T0b': T0b}
if plant == 'target':
    m0 = tuple(int(e) for e in tgt.monomial(0)); tgt = tgt - cx.from_dict({m0: 1})
elif plant == 'dropgate':
    S = {k: v for k, v in S.items() if k != 'G'}
elif plant == 'bumpM':
    m0 = tuple(int(e) for e in M.monomial(0)); M = M + cx.from_dict({m0: 10 ** 9})
ok_nonneg = all(c >= 0 for c in M.coeffs()) and all(c >= 0 for v in S.values() for c in v.coeffs()) and not M.is_zero()
S0 = M * tgt
for k, v in S.items():
    S0 = S0 - v * gates[k]
neg = 0
for c in S0.coeffs():
    if c < 0:
        neg += 1
RI.log('S0: %d terms, %d negative; M, S_g >= 0: %s' % (len(S0), neg, ok_nonneg))
RI.finish(ok_nonneg and neg == 0 and xok, cert=name, S0_terms=len(S0), S0_negative=neg, builder2_agrees=xok, plant=plant)
