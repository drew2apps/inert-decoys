"""Kill tests for the root-locus reformulation and the double-zero side formula.
KC1 Phi(iw) (study `decoy-criterion`, exact, from the Jacobian) == 1 + h_X * zeta(iw) (this study, from the symbolic coefficients), exactly,
 at all of study `decoy-criterion`'s NINE and NINE_R witnesses.
KC2 c2 = N2 / b6^3 (Re zeta = zeta0 + c2 u + O(u^2)) agrees with a high-precision finite difference at random states."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json, sys
from fractions import Fraction as Fr
import mpmath as mp
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'decoy-criterion')); import qlib
import clib, c_polys
def at(f, vals):          # exact evaluation of an fmpz_mpoly at rationals
    s = Fr(0)
    for e, c in zip(f.monoms(), f.coeffs()):
        t = Fr(int(c))
        for v, k in zip(vals, e):
            if k: t *= v ** int(k)
        s += t
    return s
ok1 = 0; tot1 = 0
for net in ('NINE', 'NINE_R'):
    W = json.load(open('../decoy-criterion/witness_%s.json' % net))
    sp_, rx, cyc = qlib.NETS[net]; n = len(sp_)
    for X, w in W.items():
        if not w: continue
        P = c_polys.polys(net, X); i = P['i']; m = P['m']
        x = [Fr(v) for v in w['x'][:n]]
        k = [Fr(v) for v in w['k'][:len(rx)]]
        N, Y = qlib.matrices(sp_, rx)
        v = []
        for r in range(len(rx)):
            pr = k[r]
            for s in range(n): pr *= x[s] ** Y[s][r]
            v.append(pr)
        c = [v[next(r for r in mode if all(r not in o for o in cyc if o is not mode))] for mode in cyc]   # private reaction per mode
        # check c reproduces all fluxes
        vv = qlib.fluxes(cyc, c, len(rx)); assert vv == v, (net, X)
        om = Fr(w['omega']); u = om * om
        h = [1 / e for e in x]
        vals = h + c + [u]
        Re, Ro, De, Do = (at(P[kk], vals) for kk in ('Re', 'Ro', 'De', 'Do'))
        R = complex(0)
        zre = (Re * De + u * Ro * Do) / (Re * Re + u * Ro * Ro)
        zim_over_w = (Do * Re - De * Ro) / (Re * Re + u * Ro * Ro)
        J = qlib.jac(N, Y, v, x); p = qlib.charpoly(J); r = qlib.charpoly(qlib.minor(J, i))
        pre, pim = qlib.phi(p, r, om)
        tot1 += 1
        ok1 += (pre == 1 + h[i] * zre and pim == h[i] * om * zim_over_w)
print('KC1 Phi == 1 + h_X zeta exactly:', ok1, 'of', tot1)
# KC2
mp.mp.dps = 60
import random
rnd = random.Random(3); good = 0; tot = 0
for X in ('M', 'Mp', 'E', 'MpE'):
    P = c_polys.polys('NINE', X); m = P['m']
    for t in range(5):
        vals = [Fr(2) ** rnd.randint(-4, 4) for _ in range(P['S']['ctx'].nvars())]; vals[P['i']] = Fr(1)
        b6, N2 = at(P['b'][m], vals[:-1] + [Fr(0)]), at(P['N2'], vals[:-1] + [Fr(0)])
        c2 = N2 / b6 ** 3
        def rez(u):
            vv = vals[:-1] + [u]
            Re, Ro, De, Do = (at(P[kk], vv) for kk in ('Re', 'Ro', 'De', 'Do'))
            return (Re * De + u * Ro * Do) / (Re * Re + u * Ro * Ro)
        eps = Fr(1, 10 ** 12)
        fd = (rez(eps) - rez(Fr(0))) / eps
        tot += 1; good += abs(float(fd - c2)) <= 1e-6 * (abs(float(c2)) + 1e-30) + 1e-9 * abs(float(fd))
print('KC2 c2 = N2/b6^3 vs finite difference:', good, 'of', tot)
