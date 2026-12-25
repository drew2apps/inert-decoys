"""Lemma M1 ("z0 >= delta1"), DFC_R on the whole positive orthant.

P = Dh2 (r3 Dh4 - r5 Dh2) - r1 Dh4^2 = Dh2^2 (-D(z)),  V = r3 Dh2 - 2 r1 Dh4,  z = Dh4/Dh2,  D(x) = r1 x^2 - r3 x + r5.
Certificate (certs/dfcr/m1_sigma1.json): sigma1 with 155 positive rational coefficients; den*sigma0 = den*P - (den*sigma1)*V
must have no negative coefficient (expected: 190,483 terms).  Hence V >= 0 => D(z) <= 0, so z >= d1 everywhere.
Planted control --plant gate: V replaced by V + c0^4 hE^4 (must leave negative coefficients).
"""
import sys, os, json, math
from fractions import Fraction as Fr
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
from lib import dfcr, runinfo as RI
plant = sys.argv[sys.argv.index('--plant') + 1] if '--plant' in sys.argv else None
ctx, g, r, D, Dh = dfcr.base()
P = Dh[2] * (r[3] * Dh[4] - r[5] * Dh[2]) - r[1] * Dh[4] * Dh[4]
V = r[3] * Dh[2] - 2 * r[1] * Dh[4]
RI.log('P %d terms (%d negative), V %d terms (%d negative)' % (len(P), sum(1 for c in P.coeffs() if c < 0), len(V), sum(1 for c in V.coeffs() if c < 0)))
cert = json.load(open(os.path.join(ROOT, 'certs', 'dfcr', 'm1_sigma1.json')))
assert cert['variables'] == dfcr.CN
sig = {tuple(k): Fr(int(n), int(dn)) for k, n, dn in cert['sigma1']}
den = 1
for v in sig.values():
    den = den * v.denominator // math.gcd(den, v.denominator)
allpos = all(v > 0 for v in sig.values())
S1 = ctx.from_dict({k: int(v * den) for k, v in sig.items()})
if plant == 'gate':
    V = V + g['c0'] ** 4 * g['hE'] ** 4
S0 = den * P - S1 * V
neg = sum(1 for c in S0.coeffs() if c < 0)
RI.log('sigma1 %d terms, all positive %s, common denominator %d; den*sigma0 %d terms, %d negative' % (len(sig), allpos, den, len(S0), neg))
ok = allpos and neg == 0 and len(P) == 132874 and len(V) == 5173
RI.finish(ok, sigma0_terms=len(S0), sigma0_negative=neg, P_terms=len(P), V_terms=len(V), plant=plant)
