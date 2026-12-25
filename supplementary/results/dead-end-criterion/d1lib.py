"""

Notation. Base network N0 (species n, rank s) at a positive steady state x0 with flux v0. Add D with
X + Y -> D (k+ = w/(X Y)), D -> X + Y (k- = w/D*), so (x0, D*) is a steady state for every w > 0 at fixed affinity.
On the augmented class (dim s+1) the characteristic polynomial is

 q_w(lam) = lam p(lam) + w r(lam) (*)

p = char poly of the base network on its class at x0 (degree s, monic);
r = degree-s polynomial, leading coeff 1/X + 1/Y + 1/D* > 0, and r = char poly (times that constant) of the base
network with D in rapid equilibrium (the w -> infinity / QSSA limit). r(lam) = p(lam) (1/D* - G(lam)),
G(lam) = lam z^T (lam I - J0)^{-1} u, u = -(e_X + e_Y), z = e_X/X + e_Y/Y.

Everything here is floating point (numpy) unless stated: exploration / computed (one implementation).
"""
import sys, os
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'studies/dead-end-map'))
import nets  # noqa: E402
from f1lib import build, rays_exhaustive  # noqa: E402


def setup(base, deads=()):
    name, sp, rx = nets.make(base, list(deads))
    n, Y, N = build(sp, rx)
    Y = np.array(Y, float); N = np.array(N, float)
    rays = rays_exhaustive([list(map(int, row)) for row in N], len(rx))
    R = np.array([[float(x) for x in ray] for ray in rays]).T  # r x nrays
    U, S, _ = np.linalg.svd(N)
    s = int((S > 1e-9).sum())
    B = U[:, :s]
    return dict(name=name, sp=sp, rx=rx, n=n, Y=Y, N=N, R=R, s=s, B=B)


def jac(net, x, v):
    return net['N'] @ np.diag(v) @ net['Y'].T @ np.diag(1.0 / x)


def charpoly_red(net, J):
    Jr = net['B'].T @ J @ net['B']
    return np.real(np.poly(Jr)), Jr  # monic, highest first


def sample_state(net, rng, lo=-3, hi=3):
    x = 10 ** rng.uniform(lo, hi, net['n'])
    c = 10 ** rng.uniform(lo, hi, net['R'].shape[1])
    v = net['R'] @ c
    return x, v


def aug_polys(net, x, v, X, Yn, Dstar):
    """p (degree s) and r (degree s) of (*) for dead end X + Y <-> D at (x, Dstar). Works by building the augmented
    Jacobian at w = 0 and w = 1 on the augmented class."""
    sp = net['sp']; i, j = sp.index(X), sp.index(Yn)
    n = net['n']
    J0 = np.zeros((n + 1, n + 1)); J0[:n, :n] = jac(net, x, v)
    u = np.zeros(n + 1); u[i] -= 1; u[j] -= 1; u[n] += 1           # stoichiometry of X + Y -> D
    z = np.zeros(n + 1); z[i] += 1 / x[i]; z[j] += 1 / x[j]; z[n] -= 1 / Dstar
    key = ('Ba', X, Yn)
    if key not in net:
        Naug = np.hstack([np.vstack([net['N'], np.zeros((1, net['N'].shape[1]))]), u[:, None]])
        Ua, Sa, _ = np.linalg.svd(Naug)
        sa = int((Sa > 1e-9).sum()); net[key] = Ua[:, :sa]
    Ba = net[key]
    q0 = np.real(np.poly(Ba.T @ J0 @ Ba))
    q1 = np.real(np.poly(Ba.T @ (J0 + np.outer(u, z)) @ Ba))
    r = (q1 - q0)[1:]          # degree s, coefficients highest first
    p = q0[:-1]                # q0 = lam p(lam)
    return p, r


def n_rhp(c):
    c = np.trim_zeros(np.asarray(c, float), 'f')
    if len(c) <= 1:
        return 0
    return int((np.roots(c).real > 0).sum())


def hurwitz_ok(c):
    """True if all roots in open LHP (float)."""
    c = np.trim_zeros(np.asarray(c, float), 'f')
    return len(c) <= 1 or bool((np.roots(c).real < 0).all())


def counts(p, r):
    """n_0 = #RHP roots of q_w for small w > 0; n_inf = #RHP roots for large w (r's roots + one root -> -inf).
    Valid when p(0) != 0 and r(0) != 0 and no roots of p, r on the imaginary axis."""
    n0 = n_rhp(p) + (1 if -r[-1] / p[-1] > 0 else 0)
    ninf = n_rhp(r)
    return n0, ninf


def hopf_ws(p, r, wgrid):
    """Locate w where #RHP(q_w) changes along wgrid; return list of (w_lo, w_hi, n_lo, n_hi, crit eig)."""
    out = []; prev = None
    for w in wgrid:
        q = np.concatenate([p, [0.0]]); q[1:] += w * r
        k = n_rhp(q)
        if prev is not None and k != prev[1]:
            ev = np.roots(q); e = ev[np.argmin(np.abs(ev.real))]
            out.append((prev[0], w, prev[1], k, e))
        prev = (w, k)
    return out
