"""Interval-certified multistationarity when no exact witness is found (the lens-style certificate).

Search (untrusted): nonlinear least squares in (mu, lambda, x) for
 N (v o exp(Y^T mu)) = 0, W ((exp(mu) - 1) o x) = 0, v = sum_a lambda_a ray_a > 0, x > 0, mu != 0,
i.e. x and x' = x o exp(mu) are steady states of one class for k = v / x^Y.
Certificate: exact rational k and totals T (rounded from the float solution), and two disjoint boxes, each proved by
the Krawczyk test to contain exactly one zero of G(x) = (f_i(x) non-pivot; W x - T): two distinct positive steady
states in the class W x = T for the rate constants k. Re-checked by census/verify.py (mpmath intervals)."""
from fractions import Fraction as Fr
import numpy as np
from scipy.optimize import least_squares
from . import steady


def sig(x, digits=10):
    """rational with about `digits` significant decimal digits"""
    from math import floor, log10
    if x == 0:
        return Fr(0)
    e = floor(log10(abs(x))) - digits + 1
    m = round(x / 10.0 ** e)
    return Fr(m) * (Fr(10) ** e)


def search(net, rays, starts=200, seed=0, budget=60.0):
    import time
    t0 = time.time(); rng = np.random.default_rng(seed)
    Y, N, _ = net.arrays(); n, r = N.shape
    W, piv = net.conservation(); pset = set(piv)
    Wf = np.array([[float(c) for c in row] for row in W]).reshape(len(W), n)
    Nind = N[[i for i in range(n) if i not in pset], :]
    R = np.array([[float(c) for c in ray] for ray in rays]).T            # r x m
    m = R.shape[1]; d = len(W)
    rs = np.abs(Nind) @ np.ones(r) + 1e-300

    def unpack(z):
        mu = z[:n]; lam = np.exp(np.clip(z[n:n + m], -40, 40)); lx = z[n + m:]
        return mu, R @ lam, np.exp(np.clip(lx, -40, 40))

    def res(z):
        mu, v, x = unpack(z)
        e = np.exp(np.clip(Y.T @ mu, -60, 60))
        a = (Nind @ (v * e)) / (np.abs(Nind) @ (v * (1 + e)) + 1e-300)
        if d:
            y = (np.exp(np.clip(mu, -60, 60)) - 1) * x
            b = (Wf @ y) / (np.abs(Wf) @ np.abs(y) + 1e-300)
            return np.r_[a, b]
        return a

    for t in range(starts):
        if time.time() - t0 > budget:
            break
        z0 = np.r_[rng.normal(0, rng.choice([0.5, 1.5, 3.0]), n), rng.normal(0, 1.5, m), rng.normal(0, 1.5, n)]
        try:
            sol = least_squares(res, z0, method='trf', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=400)
        except Exception:
            continue
        if np.max(np.abs(sol.fun)) > 1e-9:
            continue
        mu, v, x = unpack(sol.x)
        if np.max(np.abs(mu)) < 1e-2 or np.any(v <= 0):
            continue
        cert = certify(net, x, x * np.exp(mu), v / np.prod(x[:, None] ** Y, axis=0))
        if cert:
            cert['starts'] = t + 1
            return cert
    return None


def certify(net, x1, x2, kf, digits=10):
    W, piv = net.conservation(); n = net.n
    k = [sig(float(c), digits) for c in kf]
    if any(c <= 0 for c in k):
        return None
    xq = [sig(float(c), digits) for c in x1]
    T = [sum((W[a][i] * xq[i] for i in range(n) if W[a][i]), Fr(0)) for a in range(len(W))]
    S = steady.Sys(net, W, piv, T, k)
    out = []
    for x in (x1, x2):
        y = S.newton(np.array(x, float))
        if y is None:
            return None
        c = S.krawczyk(y, rel=1e-8)
        if not c.get('ok'):
            return None
        out.append(c)
    c1 = [float(v) for v in out[0]['center']]; c2 = [float(v) for v in out[1]['center']]
    if max(abs(a - b) / max(abs(a), abs(b)) for a, b in zip(c1, c2)) < 1e-6:      # boxes (rel 1e-8) must be disjoint
        return None
    return dict(k=[str(c) for c in k], T=[str(c) for c in T], rel=1e-8,
                center1=out[0]['center'], center2=out[1]['center'],
                stability=[out[0].get('stability'), out[1].get('stability')])
