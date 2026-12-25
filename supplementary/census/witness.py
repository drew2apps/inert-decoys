"""Exact two-steady-state witnesses by linear programming in the ratio coordinates.

With x' = h o x and flux v = k o x^Y, the pair (x, x') consists of two steady states of the same class for the rate
constants k = v / x^Y iff
 N v = 0, N diag(h^Y) v = 0, v > 0 (linear in v for fixed h)
 W ((h - 1) o x) = 0, x > 0 (linear in x for fixed h)
For a rational h both are LP feasibility problems; a float LP solution is snapped to the exact kernel and re-checked
in rational arithmetic, so the output (x, x', k) is an exact certificate."""
import random
from fractions import Fraction as Fr
from functools import reduce
import operator
import numpy as np
from scipy.optimize import linprog
from .certs import kernel_basis


def _interior(rows, ncols):
    """float LP: v >= t, sum v = 1, rows v = 0, maximise t.  Returns v or None."""
    A = np.array([[float(c) for c in row] for row in rows]).reshape(len(rows), ncols)
    if len(rows):
        sc = np.abs(A).max(axis=1, keepdims=True); sc[sc == 0] = 1; A = A / sc
    c = np.r_[np.zeros(ncols), -1.0]
    A_eq = np.vstack([np.c_[A, np.zeros(len(rows))], np.r_[np.ones(ncols), 0.0][None, :]])
    b_eq = np.r_[np.zeros(len(rows)), 1.0]
    A_ub = np.c_[-np.eye(ncols), np.ones(ncols)]
    res = linprog(c, A_ub=A_ub, b_ub=np.zeros(ncols), A_eq=A_eq, b_eq=b_eq,
                  bounds=[(0, None)] * ncols + [(None, None)], method='highs')
    if res.status != 0 or res.x[-1] < 1e-9:
        return None
    return res.x[:ncols]


def _exact_positive(rows, ncols):
    vf = _interior(rows, ncols)
    if vf is None:
        return None
    basis, free = kernel_basis(rows, ncols)
    if not basis:
        return None
    for den in (10 ** 3, 10 ** 6, 10 ** 9, 10 ** 12):
        scale = 1.0 / max(vf[f] for f in free) if max(vf[f] for f in free) > 0 else 1.0
        v = [Fr(0)] * ncols
        for b, f in zip(basis, free):
            q = Fr(float(vf[f] * scale)).limit_denominator(den)
            if q:
                v = [a + q * c for a, c in zip(v, b)]
        if all(c > 0 for c in v):
            return v
    return None


def witness_for_h(net, h):
    n, r = net.n, net.r
    hY = [reduce(operator.mul, (h[i] ** net.Y[i][j] for i in range(n) if net.Y[i][j]), Fr(1)) for j in range(r)]
    if all(c == 1 for c in hY):
        return None
    W, piv = net.conservation()
    pset = set(piv)
    rowsN = [[net.Nm[i][j] for j in range(r)] for i in range(n) if i not in pset]      # independent rows of N
    rows = rowsN + [[row[j] * hY[j] for j in range(r)] for row in rowsN]
    v = _exact_positive(rows, r)
    if v is None:
        return None
    if W:
        xr = _exact_positive([[W[a][i] * (h[i] - 1) for i in range(n)] for a in range(len(W))], n)
        if xr is None:
            return None
        x = xr
    else:
        x = [Fr(1)] * n
    x2 = [h[i] * x[i] for i in range(n)]
    k = [v[j] / reduce(operator.mul, (x[i] ** net.Y[i][j] for i in range(n) if net.Y[i][j]), Fr(1)) for j in range(r)]
    if not check_witness(net, x, x2, k):
        return None
    from .certs import detM
    for pt in (x, x2):                         # both points must be isolated in the class (det M != 0)
        vv = [k[j] * reduce(operator.mul, (pt[i] ** net.Y[i][j] for i in range(n) if net.Y[i][j]), Fr(1)) for j in range(r)]
        if detM(net, pt, vv) == 0:
            return None
    return dict(x=[str(c) for c in x], x2=[str(c) for c in x2], k=[str(c) for c in k], h=[str(c) for c in h])


def check_witness(net, x, x2, k):
    """Exact check, independent of how the witness was found."""
    n = net.n
    if list(x) == list(x2) or any(c <= 0 for c in list(x) + list(x2) + list(k)):
        return False
    if any(c != 0 for c in net.rhs_exact(x, k)) or any(c != 0 for c in net.rhs_exact(x2, k)):
        return False
    W, piv = net.conservation()
    return all(sum((W[a][i] * (x2[i] - x[i]) for i in range(n)), Fr(0)) == 0 for a in range(len(W)))


def search(net, tries=3000, seed=0, budget=None):
    import time
    t0 = time.time(); rng = random.Random(seed); n = net.n
    W, piv = net.conservation()
    for t in range(tries):
        if budget and time.time() - t0 > budget:
            break
        mode = rng.random()
        h = []
        for i in range(n):
            if mode < 0.3 and rng.random() < 0.4:
                h.append(Fr(1))
            else:
                a, b = rng.randint(1, 12), rng.randint(1, 12)
                e = rng.choice([0, 0, 0, 1, -1, 2, -2])
                h.append(Fr(a, b) * Fr(10) ** e if mode > 0.6 else Fr(a, b))
        w = witness_for_h(net, h)
        if w is not None:
            w['tries'] = t + 1
            return w
    return None


def lean_witness(net, w):
    """Integer data for lean/Witness.lean: a, b, D, c, mu, t  (x = a/D, x' = b/D, k proportional to c,
    t (b - a) = sum_j mu_j nu_j), plus the integer network (y, nu) with nu scaled to integers per reaction."""
    from math import lcm, gcd
    import flint
    n, r = net.n, net.r
    x = [Fr(c) for c in w['x']]; x2 = [Fr(c) for c in w['x2']]; k = [Fr(c) for c in w['k']]
    D = reduce(lcm, [c.denominator for c in x + x2], 1)
    a = [int(c * D) for c in x]; b = [int(c * D) for c in x2]
    # scale each reaction's nu to integers (nu_j -> m_j nu_j, k_j -> k_j / m_j keeps the ODE)
    m = [reduce(lcm, [net.Nm[i][j].denominator for i in range(n)], 1) for j in range(r)]
    nu = [[int(net.Nm[i][j] * m[j]) for i in range(n)] for j in range(r)]
    kk = [k[j] / m[j] for j in range(r)]
    L = reduce(lcm, [c.denominator for c in kk], 1)
    c = [int(q * L) for q in kk]; g = reduce(gcd, c); c = [q // g for q in c]
    # mu: solve N' mu = b - a over Q
    A = flint.fmpq_mat(n, r, [flint.fmpq(nu[j][i]) for i in range(n) for j in range(r)])
    rhs = flint.fmpq_mat(n, 1, [flint.fmpq(b[i] - a[i]) for i in range(n)])
    aug = flint.fmpq_mat(n, r + 1, [(A[i, j] if j < r else rhs[i, 0]) for i in range(n) for j in range(r + 1)])
    R, rk = aug.rref()
    mu = [Fr(0)] * r; row = 0
    for col in range(r):
        if row < rk and R[row, col] != 0:
            q = R[row, r]; mu[col] = Fr(int(q.p), int(q.q)); row += 1
    t = reduce(lcm, [q.denominator for q in mu], 1)
    mui = [int(q * t) for q in mu]
    y = [[net.Y[i][j] for i in range(n)] for j in range(r)]
    return dict(s=n, y=y, nu=nu, a=a, b=b, D=D, c=c, mu=mui, t=t)
