"""Exact check of the threshold condition of the general-theory paper, Prop. 30, on DFC and DFC_R.

At random rational steady states (4 per network) and for each of the 9 species X, the decoy X + Z <-> XZ is added
with a random rational K_d and k_on, and the constant term of the reduced characteristic polynomial of the extended
network, computed from its reaction list alone, is compared with k_on ((K_d + x_X)^2 p0 + Z_tot K_d r0)/(K_d + x_X).
Where p0 r0 < 0 the total Z_tot = -(K_d + x_X)^2 p0/(K_d r0) is also tested: the extended system must have one more
zero eigenvalue there.  72 (state, species) pairs, about 10 s.
usage: python3 -I threshold_identity.py [--plant]     (--plant alters p0 by 1/1000: must FAIL)"""
import random, sys
from fractions import Fraction as Fr

SP = ['M', 'Mp', 'Mpp', 'E', 'F', 'ME', 'MpE', 'MppF', 'MpF']
CYC = [('M', 'E', 'ME', 'Mp'), ('Mp', 'E', 'MpE', 'Mpp'), ('Mpp', 'F', 'MppF', 'Mp'), ('Mp', 'F', 'MpF', 'M')]
rnd = random.Random(20261224)
q = lambda: Fr(rnd.randint(1, 60), rnd.randint(1, 60))


def charpoly(A):
    """Coefficients c[0..n] of det(t - A), c[n] = 1 (Faddeev-LeVerrier)."""
    n = len(A); c = [Fr(0)] * n + [Fr(1)]; M = [[Fr(0)] * n for _ in range(n)]
    for k in range(1, n + 1):
        M = [[sum(A[i][l] * M[l][j] for l in range(n)) + (c[n - k + 1] if i == j else 0) for j in range(n)]
             for i in range(n)]
        c[n - k] = -sum(A[i][l] * M[l][i] for i in range(n) for l in range(n)) / k
    return c


def jacobian(species, reactions, x):
    """reactions: (reactants, products, flux at x), all reactant coefficients 1."""
    ix = {s: i for i, s in enumerate(species)}; n = len(species); J = [[Fr(0)] * n for _ in range(n)]
    for rea, pro, v in reactions:
        for s in rea:
            d = v / x[s]
            for t in rea: J[ix[t]][ix[s]] -= d
            for t in pro: J[ix[t]][ix[s]] += d
    return J


bad = pairs = thresholds = 0
for reversible in (False, True):
    for _ in range(4):
        x = {s: q() for s in SP}; f1, f2 = q(), q(); rx = []
        for (s, e, c, p), f in zip(CYC, (f1, f2, f2, f1)):
            u = q() if reversible else Fr(0)
            rx += [((s, e), (c,), f + u), ((c,), (p, e), f)] + ([((c,), (s, e), u)] if reversible else [])
        J = jacobian(SP, rx, x); p0 = charpoly(J)[3]
        if '--plant' in sys.argv: p0 *= Fr(1001, 1000)
        for i, X in enumerate(SP):
            Jx = [[J[a][b] for b in range(9) if b != i] for a in range(9) if a != i]
            r0 = charpoly(Jx)[2]                       # X lies in one of the three conservation laws
            def ext0(Kd, kon, Z):
                z = Z * Kd / (Kd + x[X]); w = Z - z
                y = dict(x, Z=z, XZ=w); v = kon * x[X] * z
                assert v == kon * Kd * w
                return charpoly(jacobian(SP + ['Z', 'XZ'], rx + [((X, 'Z'), ('XZ',), v), (('XZ',), (X, 'Z'), v)], y))[4]
            Kd, kon, Z = q(), q(), q(); pairs += 1
            bad += ext0(Kd, kon, Z) != kon * ((Kd + x[X]) ** 2 * p0 + Z * Kd * r0) / (Kd + x[X])
            if p0 * r0 < 0:
                thresholds += 1; bad += ext0(Kd, kon, -(Kd + x[X]) ** 2 * p0 / (Kd * r0)) != 0
print('%d pairs, %d thresholds, %d mismatches' % (pairs, thresholds, bad))
print('RESULT ' + ('OK' if bad == 0 and thresholds else 'FAIL')); sys.exit(bool(bad) or not thresholds)
