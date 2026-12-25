"""Certificates for mass-action networks. Generators may use floating point (LP, ODE integration); every certificate
is a small exact object (rationals) that `census/verify.py` re-checks without this file.

 no_flux z with z^T N >= 0, != 0 => no positive steady state for any rate constants
 conservative w > 0 with w^T N = 0
 siphons every minimal siphon contains the support of a nonnegative conservation law
 => no boundary steady state in any class that meets the positive orthant (Angeli-De Leenheer-Sontag)
 degree (x, v): v > 0 in ker N, sign det M(x, v) = (-1)^(s+1), with the two items above
 => >= 2 positive steady states in the class of x for k = v / x^Y (Conradi-Feliu-Mincheva-Wiuf 2017)
 witness (x, x', k) exact: two distinct positive steady states in one class
"""
import random, itertools
from fractions import Fraction as Fr
from functools import reduce
import operator
import numpy as np
import flint
from scipy.optimize import linprog


def fq(c):
    c = Fr(c); return flint.fmpq(c.numerator, c.denominator)


def to_fr(q):
    return Fr(int(q.p), int(q.q))


def kernel_basis(rows, ncols):
    """Right kernel of the matrix with the given rows (lists of Fractions): rref-style basis, each vector has a 1 at
    its own free column and 0 at the other free columns. Returns (basis, free_columns)."""
    if not rows:
        return [[Fr(int(i == j)) for j in range(ncols)] for i in range(ncols)], list(range(ncols))
    A = flint.fmpq_mat(len(rows), ncols, [fq(c) for row in rows for c in row])
    R, rk = A.rref()
    pivs = []; row = 0
    for c in range(ncols):
        if row < rk and R[row, c] != 0:
            pivs.append(c); row += 1
    free = [c for c in range(ncols) if c not in set(pivs)]
    basis = []
    for f in free:
        v = [Fr(0)] * ncols; v[f] = Fr(1)
        for i, p in enumerate(pivs):
            if R[i, f] != 0:
                v[p] = -to_fr(R[i, f])
        basis.append(v)
    return basis, free


def snap_to_kernel(basis, free, vfloat, den=10 ** 6):
    v = [Fr(0)] * len(vfloat)
    for b, f in zip(basis, free):
        q = Fr(float(vfloat[f])).limit_denominator(den)
        if q:
            v = [a + q * c for a, c in zip(v, b)]
    return v


# ---------- positive flux / Farkas ----------
def flux_rays(net, extra=40, seed=0):
    """Extreme rays of the flux cone {v >= 0, N v = 0} found by LPs, as exact rational vectors.
    Returns (rays, covered) where covered[j] says whether reaction j is in the support of some ray."""
    Y, N, k = net.arrays(); n, r = N.shape
    rng = np.random.default_rng(seed)
    rays = {}
    Nrows = [[net.Nm[i][j] for j in range(r)] for i in range(n)]

    def add(vf):
        supp = tuple(j for j in range(r) if vf[j] > 1e-9)
        if not supp or supp in rays:
            return
        sub = [[row[j] for j in supp] for row in Nrows]
        b, free = kernel_basis(sub, len(supp))
        if len(b) != 1:
            return                                   # not an extreme ray (degenerate LP solution); skip
        w = b[0]
        if any(c == 0 for c in w):
            return
        if all(c < 0 for c in w):
            w = [-c for c in w]
        if not all(c > 0 for c in w):
            return
        v = [Fr(0)] * r
        for j, c in zip(supp, w):
            v[j] = c
        rays[supp] = v

    A_eq = np.vstack([N, np.ones((1, r))]); b_eq = np.r_[np.zeros(n), 1.0]
    objs = [-np.eye(r)[j] for j in range(r)] + [rng.uniform(0.1, 1, r) for _ in range(extra)]
    for c in objs:
        res = linprog(c, A_eq=A_eq, b_eq=b_eq, bounds=[(0, None)] * r, method='highs-ds')
        if res.status == 0:
            add(res.x)
    covered = [any(v[j] > 0 for v in rays.values()) for j in range(r)]
    return list(rays.values()), covered


def farkas_no_flux(net):
    """Exact z with z^T N >= 0 and z^T N != 0 (then no positive flux vector, so no positive steady state), or None."""
    Y, N, k = net.arrays(); n, r = N.shape
    # maximise sum(z^T N) subject to z^T N >= 0, sum <= 1, |z| bounded
    res = linprog(-(N.sum(axis=1)), A_ub=np.vstack([-N.T, N.sum(axis=1)[None, :]]), b_ub=np.r_[np.zeros(r), 1.0],
                  bounds=[(-1e3, 1e3)] * n, method='highs')
    if res.status != 0 or -res.fun < 1e-7:
        return None
    for den in (1, 2, 6, 12, 60, 10 ** 3, 10 ** 6):
        scale = 1.0 / max(np.abs(res.x).max(), 1e-12)
        z = [Fr(float(a * scale)).limit_denominator(den) for a in res.x]
        zN = [sum((z[i] * net.Nm[i][j] for i in range(n) if z[i]), Fr(0)) for j in range(r)]
        if all(c >= 0 for c in zN) and any(c > 0 for c in zN):
            return z
    return None


# ---------- conservation, siphons ----------
def positive_conservation(net):
    W, piv = net.conservation()
    if len(W) == 0:
        return None
    Wf = np.array([[float(c) for c in row] for row in W])
    d, n = Wf.shape
    # w = c^T W >= 1 componentwise
    res = linprog(np.zeros(d), A_ub=-Wf.T, b_ub=-np.ones(n), bounds=[(None, None)] * d, method='highs')
    if res.status != 0:
        return None
    for den in (1, 2, 6, 60, 10 ** 4, 10 ** 8):
        c = [Fr(float(a)).limit_denominator(den) for a in res.x]
        w = [sum((c[a] * W[a][i] for a in range(d)), Fr(0)) for i in range(n)]
        if all(x > 0 for x in w):
            return w
    return None


def minimal_siphons(net, cap=5000):
    """Minimal siphons (sets Z of species: every reaction with a product in Z has a reactant in Z), by SAT with
    blocking clauses. Returns list of sorted tuples, or None if more than `cap`."""
    from pysat.solvers import Glucose3
    n, r = net.n, net.r
    react = [[i for i in range(n) if net.Y[i][j] > 0] for j in range(r)]
    prod = [[i for i in range(n) if Fr(net.Y[i][j]) + net.Nm[i][j] > 0] for j in range(r)]

    def is_siphon(Z):
        Zs = set(Z)
        return all(not (set(prod[j]) & Zs) or (set(react[j]) & Zs) for j in range(r))

    def shrink(Z):
        Z = list(Z)
        for i in list(Z):
            T = set(Z) - {i}
            # largest siphon inside T
            changed = True
            while changed and T:
                changed = False
                for j in range(r):
                    bad = set(prod[j]) & T
                    if bad and not (set(react[j]) & T):
                        T -= bad; changed = True
            if T:
                Z = sorted(T)
                return shrink(Z)
        return tuple(sorted(Z))

    s = Glucose3()
    s.add_clause([i + 1 for i in range(n)])
    for j in range(r):
        for i in prod[j]:
            s.add_clause([-(i + 1)] + [l + 1 for l in react[j]])
    out = []
    while s.solve():
        Z = [i for i, lit in enumerate(s.get_model()[:n]) if lit > 0]
        Zm = shrink(Z)
        assert is_siphon(Zm)
        out.append(Zm)
        s.add_clause([-(i + 1) for i in Zm])
        if len(out) > cap:
            return None
    return out


def conservation_in(net, Z):
    """Exact nonnegative, nonzero conservation law supported inside Z, or None."""
    Z = list(Z); r = net.r
    rows = [[net.Nm[i][j] for i in Z] for j in range(r)]            # (N_Z)^T
    basis, free = kernel_basis(rows, len(Z))
    if not basis:
        return None
    for b in basis:                                                  # often a basis vector is already nonnegative
        if all(c >= 0 for c in b):
            return dict(zip(Z, b))
        if all(c <= 0 for c in b):
            return dict(zip(Z, [-c for c in b]))
    B = np.array([[float(c) for c in b] for b in basis])             # w = a^T B >= 0, sum = 1
    res = linprog(np.zeros(len(basis)), A_ub=-B.T, b_ub=np.zeros(len(Z)), A_eq=B.sum(axis=1)[None, :], b_eq=[1.0],
                  bounds=[(None, None)] * len(basis), method='highs')
    if res.status != 0:
        return None
    for den in (1, 2, 6, 60, 10 ** 4):
        sc = 1.0 / max(np.abs(res.x).max(), 1e-12)
        a = [Fr(float(x * sc)).limit_denominator(den) for x in res.x]
        w = [sum((a[t] * basis[t][i] for t in range(len(basis))), Fr(0)) for i in range(len(Z))]
        if all(c >= 0 for c in w) and any(c > 0 for c in w):
            return dict(zip(Z, w))
    return None


def siphon_certificate(net, cap=5000):
    """('ok', [(siphon, law)]) if every minimal siphon contains the support of a nonnegative conservation law;
    ('critical', siphon) if one does not (boundary steady states cannot be excluded this way); ('too_many', None)."""
    S = minimal_siphons(net, cap)
    if S is None:
        return 'too_many', None
    cert = []
    for Z in S:
        w = conservation_in(net, Z)
        if w is None:
            return 'critical', Z
        cert.append((list(Z), {str(i): str(c) for i, c in w.items() if c != 0}))
    return 'ok', cert


# ---------- the matrix M(x, v) and its determinant ----------
def detM(net, x, v):
    """det of M: row i = (N diag(v) Y^T diag(1/x))_i for non-pivot i, = W row for the pivot rows of the reduced
    conservation matrix. Exact (Fractions in, Fraction out)."""
    n, r = net.n, net.r
    W, piv = net.conservation()
    prow = {p: a for a, p in enumerate(piv)}
    ent = []
    for i in range(n):
        if i in prow:
            ent.extend(fq(c) for c in W[prow[i]])
        else:
            row = [Fr(0)] * n
            for j in range(r):
                c = net.Nm[i][j]
                if c == 0:
                    continue
                cv = c * v[j]
                for l in range(n):
                    if net.Y[l][j]:
                        row[l] += cv * net.Y[l][j]
            ent.extend(fq(row[l] / x[l]) for l in range(n))
    return to_fr(flint.fmpq_mat(n, n, ent).det())


def rand_pos(rng, lo=-3, hi=3):
    e = rng.randint(lo, hi)
    return Fr(rng.randint(1, 9), rng.randint(1, 9)) * (Fr(10) ** e)


def degree_search(net, rays, tries=3000, seed=0, want=None):
    """Sample exact (x, v) and return the first with sign det M = `want` (default (-1)^(s+1)); also counts signs."""
    rng = random.Random(seed); s = net.rank(); n, r = net.n, net.r
    want = (-1) ** (s + 1) if want is None else want
    counts = {1: 0, -1: 0, 0: 0}
    for t in range(tries):
        spread = rng.choice([0, 1, 2, 3, 5])
        lam = [rand_pos(rng, -spread, spread) for _ in rays]
        v = [sum((lam[a] * rays[a][j] for a in range(len(rays)) if rays[a][j]), Fr(0)) for j in range(r)]
        if any(c <= 0 for c in v):
            return None, counts
        sx = rng.choice([0, 1, 2, 3, 5])
        x = [rand_pos(rng, -sx, sx) for _ in range(n)]
        d = detM(net, x, v)
        sg = (d > 0) - (d < 0)
        counts[sg] += 1
        if sg == want:
            return dict(x=[str(c) for c in x], v=[str(c) for c in v], det=str(d), s=s, tries=t + 1), counts
    return None, counts
