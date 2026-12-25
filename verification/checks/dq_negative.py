"""D(q0) < 0:  -D(q) den^2 = -(r1 num^2 - r3 num den + r5 den^2) has no negative coefficient, with num = r1 r4 - r5,
den = r1 r2 - r3 (both coefficientwise >= 0), q = num/den.
  --face : on the DFC face (c2 = c3 = c4 = c5 = 0; expected 92,865 terms)          [quick]
  --orthant : DFC_R on the whole positive orthant (expected 14,812,669 terms)       [full; about 2.5 GB]
Planted control --plant sign: r5 replaced by r5 + c0^2 c1^2 hE^5 (must create negative coefficients).
"""
import sys, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
from lib import dfcr, runinfo as RI
face = '--orthant' not in sys.argv
plant = sys.argv[sys.argv.index('--plant') + 1] if '--plant' in sys.argv else None
ctx, g, r, D, Dh = dfcr.base(face=face)
r5 = r[5] + (g['c0'] ** 2 * g['c1'] ** 2 * g['hE'] ** 5 if plant == 'sign' else 0)
num = r[1] * r[4] - r5
den = r[1] * r[2] - r[3]
nn = sum(1 for c in num.coeffs() if c < 0); nd = sum(1 for c in den.coeffs() if c < 0)
X = -(r[1] * num * num - r[3] * num * den + r5 * den * den)
del num, den
n = len(X)
neg = 0
for c in X.coeffs():
    if c < 0:
        neg += 1
RI.log('%s: -D(q) den^2 %d terms, %d negative; num, den negative coefficients: %d, %d' % ('DFC face' if face else 'DFC_R orthant', n, neg, nn, nd))
exp = 92865 if face else 14812669
RI.finish(neg == 0 and nn == 0 and nd == 0 and n == exp, region='face' if face else 'orthant', terms=n, negative=neg, plant=plant)
