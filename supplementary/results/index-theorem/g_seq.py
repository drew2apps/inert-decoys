"""Sequestration and slowness needed for a decoy pair, from Q2: with Phi = p(iw)/r(iw) = a + ib (a<0<b),
kappa = alpha/beta = |Phi|^2/|a| (buffering), beta/w = |a|/b (binder relaxation / frequency).
Bound/free ratio of X satisfies xz/x_X = kon z/koff > kappa, so bound fraction > kappa/(1+kappa).
For every firing (state, X) in the census saddles and in NINE/NINE_R/nsite3/Markevich survey saddles: minimum of kappa
over the firing frequencies (dense log grid + refinement, floats; D)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json, math
import numpy as np
from fractions import Fraction as Fr
import gfast, glib
def phi_np(P, R, w):
    pc = [float(c) for c in P.coeffs()]; rc = [float(c) for c in R.coeffs()]
    s = 1j * w
    pv = sum(c * s ** k for k, c in enumerate(pc)); rv = sum(c * s ** k for k, c in enumerate(rc))
    return pv / rv
def kmin(P, R):
    ws = np.logspace(-9, 6, 30001); ph = phi_np(P, R, ws)
    ok = (ph.real < 0) & (ph.imag > 0)
    if not ok.any(): return None
    kap = np.abs(ph) ** 2 / np.abs(ph.real); kap[~ok] = np.inf
    i = int(np.argmin(kap)); return dict(kappa_min=float(kap[i]), w=float(ws[i]), beta_over_w=float(abs(ph[i].real) / ph[i].imag),
                                        bound_fraction_min=float(kap[i] / (1 + kap[i])))
res = {}
cen = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'census_full.json')))
V = json.load(open(os.path.join(glib.ROOT, 'data', 'verdicts.json')))
for mid, rows in cen.items():
    if not isinstance(rows, list): continue
    w = V[mid]['structural']['witness']; S, rx = glib.thmD.from_extraction(mid); N, Y = glib.thmD.mats(S, rx)
    k = [Fr(t) for t in w['k']]
    for row in rows:
        if row.get('nP', 0) < 1: continue
        x = [Fr(t) for t in w[row['pt']]]
        v = [k[j] * math.prod([x[s] ** Y[s][j] for s in range(len(S))]) for j in range(len(rx))]
        a = gfast.analyse(S, N, Y, x, v); J = gfast.jac(N, Y, v, x)
        for X, d in row['per'].items():
            if not d['fires']: continue
            i = S.index(X); _, R = gfast.strip_low(gfast.cpoly([[c for b, c in enumerate(r) if b != i] for kk, r in enumerate(J) if kk != i]))
            res['%s/%s/%s' % (mid, row['pt'], X)] = kmin(a['P'], R)
vals = [r['bound_fraction_min'] for r in res.values() if r]
print('census firing pairs', len(res), 'min bound fraction needed: median %.4f, range %.4f..%.6f' % (np.median(vals), min(vals), max(vals)))
for kk, r in sorted(res.items(), key=lambda t: t[1]['kappa_min'] if t[1] else 1e99)[:6]: print(kk, r)
json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'sequestration_census.json'), 'w'), indent=1)
