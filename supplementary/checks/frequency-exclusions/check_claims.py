"""check `frequency-exclusions` numerical checks of side claims (computed).
 L1 lines of M with d6 = 0 < b6: 'every state is stable' (REPORT item 5) -- Hurwitz test over h_M in 10^[-8,8]
 L2 lines of M with d6 > 0: 'stable states unbounded above' needs D_M (deg 5) Hurwitz -- test D_M and P at h_M -> big
 L3 Lemma A5 at fold states (a6(t_f) = 0 => a5(t_f) > 0), every X with b6 < 0 < d6, NINE and NINE_R
 L4 P1/P2 low-frequency signs near the corner b6 = d6 = 0 (ME any state; M stable): first w at which zeta / Phi is in
 open Q2, normalised by b1 -- shows whether w0 is uniform"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json, time, numpy as np
from scipy.optimize import brentq
import check_num as N
rng = np.random.default_rng(2828); t0 = time.time(); out = {}
from fractions import Fraction as Fr
def _det(A):
    A = [r[:] for r in A]; n = len(A); dt = Fr(1)
    for k in range(n):
        p = next((i for i in range(k, n) if A[i][k] != 0), None)
        if p is None: return Fr(0)
        if p != k: A[k], A[p] = A[p], A[k]; dt = -dt
        dt *= A[k][k]
        for i in range(k + 1, n):
            f = A[i][k] / A[k][k]
            for j in range(k, n): A[i][j] -= f * A[k][j]
    return dt
def hurwitz(co):
    """exact Hurwitz test of the float polynomial co (leading first), all minors > 0"""
    a = [Fr(float(c)) for c in co]; n = len(a) - 1
    if a[0] <= 0: a = [-x for x in a]
    for m in range(1, n + 1):
        H = [[a[2 * (j + 1) - (i + 1)] if 0 <= 2 * (j + 1) - (i + 1) <= n else Fr(0) for j in range(m)] for i in range(m)]
        if _det(H) <= 0: return False
    return True
for net in ['NINE', 'NINE_R']:
    M = N.model(net, 'M'); nv = M['nv']; i = M['i']
    # L1/L2
    n1 = bad1 = n2 = bad2 = dnh = 0; ex1 = None
    for t in range(1500 if net == 'NINE' else 700):
        x = np.exp(rng.uniform(-6, 6, nv)); x[9] = 1.0
        b, d = N.bdval(M, x)
        if d[6] > 0:
            n2 += 1; dh = hurwitz(d[1:]); dnh += int(not dh)
            bad2 += int(not hurwitz(b + 1e8 * abs(b[1] / d[1]) * d))
        # solve d6 = 0 along a random coordinate (not h_M)
        k = rng.choice([j for j in range(nv) if j not in (i, 9)])
        def f(s):
            y = x.copy(); y[k] = np.exp(s); return N.bdval(M, y)[1][6] / M['nd6'](*y)
        try:
            lo, hi = -12, 12
            if f(lo) * f(hi) > 0: continue
            s = brentq(f, lo, hi, xtol=1e-14); y = x.copy(); y[k] = np.exp(s)
        except Exception: continue
        b, d = N.bdval(M, y)
        if b[6] <= 0: continue
        n1 += 1
        for hX in abs(b[1] / max(d[1], 1e-300)) * np.logspace(-8, 8, 17):
            if not hurwitz(b + hX * d):
                bad1 += 1; ex1 = dict(x=list(map(float, y)), hX=float(hX), d6n=float(d[6] / M['nd6'](*y))); break
    out[f'{net} L1'] = dict(lines=n1, unstable_lines=bad1, example=ex1)
    out[f'{net} L2'] = dict(states_d6pos=n2, D_not_Hurwitz=dnh, P_unstable_at_large_hX=bad2)
    print(net, 'L1', out[f'{net} L1']['lines'], out[f'{net} L1']['unstable_lines'], ' L2', out[f'{net} L2'], flush=True)
    # L3 Lemma A5 at folds
    nf = badf = 0; minr = 9
    for X in N.L.SPEC:
        MX = N.model(net, X); iX = MX['i']
        for t in range(600):
            x = np.exp(rng.uniform(-6, 6, nv)); x[9] = 1.0; b, d = N.bdval(MX, x)
            if not (b[6] < 0 < d[6]): continue
            tf = -b[6] / d[6]; a = b + tf * d; nf += 1
            scale = abs(b[5]) + tf * abs(d[5]); r = a[5] / scale; minr = min(minr, r); badf += int(r <= 0)
    out[f'{net} L3'] = dict(folds=nf, a5_nonpositive=badf, min_normalised_a5=float(minr))
    print(net, 'L3', out[f'{net} L3'], flush=True)
print(json.dumps(out, indent=1)); json.dump(out, open('claims.json', 'w'), indent=1)
print('secs', round(time.time() - t0))
