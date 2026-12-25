"""earlier study `decoy-criterion`: exact "Nyquist quadrant" criterion for Hopf points created by one inert binder (decoy).

Core network N (mass action) at a positive steady state x; decoy extension N + (X + Z <-> XZ), Z a new species.
alpha = kon*z, beta = kon*x_X + koff. Theorem Q1: chi_ext(l) = (l + beta) p(l) + alpha * l * r_X(l),
p = char poly of the full Jacobian J of N, r_X = char poly of J with row/column X deleted (X clamped).
Theorem Q2: +-i*w is an eigenvalue for some alpha, beta > 0 iff Phi(iw) = p(iw) / (iw r_X(iw)) lies in the open
second quadrant; then beta = w*(-Re Phi)/Im Phi and alpha = Im Phi * (beta^2 + w^2) / w (rational if w is).

Everything exact is done over Q with python-flint; floats are used only to propose candidates.
"""
from fractions import Fraction as Fr
from math import gcd
import numpy as np
import flint

NETS = {
    'NINE': (['M', 'Mp', 'Mpp', 'E', 'F', 'ME', 'MpE', 'MppF', 'MpF'],
             [('M+E', 'ME'), ('ME', 'Mp+E'), ('Mp+E', 'MpE'), ('MpE', 'Mpp+E'),
              ('Mpp+F', 'MppF'), ('MppF', 'Mp+F'), ('Mp+F', 'MpF'), ('MpF', 'M+F')],
             [[0, 1, 6, 7], [2, 3, 4, 5]]),
    'ONE': (['S0', 'S1', 'E', 'F', 'C1', 'C2'],
            [('S0+E', 'C1'), ('C1', 'S1+E'), ('S1+F', 'C2'), ('C2', 'S0+F')], [[0, 1, 2, 3]]),
}
NETS['NINE_R'] = (NETS['NINE'][0], NETS['NINE'][1] + [('ME', 'M+E'), ('MpE', 'Mp+E'), ('MppF', 'Mpp+F'), ('MpF', 'Mp+F')],
                  NETS['NINE'][2] + [[0, 8], [2, 9], [4, 10], [6, 11]])
NETS['ONE_R'] = (NETS['ONE'][0], NETS['ONE'][1] + [('C1', 'S0+E'), ('C2', 'S1+F')], NETS['ONE'][2] + [[0, 4], [2, 5]])


def matrices(sp, rx):
    ix = {s: i for i, s in enumerate(sp)}
    N = [[0] * len(rx) for _ in sp]
    Y = [[0] * len(rx) for _ in sp]
    for j, (a, b) in enumerate(rx):
        for s in a.split('+'):
            N[ix[s]][j] -= 1
            Y[ix[s]][j] += 1
        for s in b.split('+'):
            N[ix[s]][j] += 1
    return N, Y


def fluxes(cyc, c, nr):
    v = [Fr(0)] * nr
    for cj, mode in zip(c, cyc):
        for r in mode:
            v[r] += cj
    return v


def jac(N, Y, v, x):
    n, nr = len(N), len(v)
    return [[sum(N[i][r] * v[r] * Y[j][r] for r in range(nr)) / x[j] for j in range(n)] for i in range(n)]


def fq(a):
    a = Fr(a)
    return flint.fmpq(a.numerator, a.denominator)


def charpoly(J):
    n = len(J)
    cs = flint.fmpq_mat(n, n, [fq(e) for row in J for e in row]).charpoly().coeffs()
    return [Fr(int(c.p), int(c.q)) for c in cs]          # low -> high


def minor(J, i):
    return [[e for b, e in enumerate(row) if b != i] for a, row in enumerate(J) if a != i]


def at_iw(co, w):
    """value of sum co[k] l^k at l = i*w, as (re, im), exact."""
    re = sum(c * (-1) ** (k // 2) * w ** k for k, c in enumerate(co) if k % 2 == 0)
    im = sum(c * (-1) ** ((k - 1) // 2) * w ** k for k, c in enumerate(co) if k % 2 == 1)
    return re, im


def phi(p, r, w):
    """Phi(iw) = p(iw) / (iw r(iw)) exactly."""
    pr, pi = at_iw(p, w)
    rr, ri = at_iw(r, w)
    dr, di = -w * ri, w * rr                       # iw * r(iw)
    den = dr * dr + di * di
    return (pr * dr + pi * di) / den, (pi * dr - pr * di) / den


def padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def q1_poly(p, r, alpha, beta):
    """(l + beta) p + alpha l r, low -> high."""
    return padd(padd([Fr(0)] + list(p), [beta * c for c in p]), [Fr(0)] + [alpha * c for c in r])


def hurwitz_minors(co_low):
    a = list(reversed(co_low))                     # a[0] leading
    n = len(a) - 1
    out = []
    for m in range(1, n + 1):
        H = [[(a[2 * (j + 1) - (i + 1)] if 0 <= 2 * (j + 1) - (i + 1) <= n else Fr(0)) for j in range(m)] for i in range(m)]
        d = flint.fmpq_mat(m, m, [fq(e) for row in H for e in row]).det()
        out.append(Fr(int(d.p), int(d.q)))
    return out


def polydiv(num, den):
    num = list(num)
    q = [Fr(0)] * (len(num) - len(den) + 1)
    for k in range(len(q) - 1, -1, -1):
        q[k] = num[k + len(den) - 1] / den[-1]
        for j, d in enumerate(den):
            num[k + j] -= q[k] * d
    return q, num[:len(den) - 1]


def kernel_vector(J, w):
    """integer u with (J^2 + w^2) u = 0, and v = -J u / w  (so J u = -w v, J v = w u)."""
    n = len(J)
    Jm = flint.fmpq_mat(n, n, [fq(e) for row in J for e in row])
    M = Jm * Jm + flint.fmpq_mat(n, n, [fq(w * w) if i == j else fq(0) for i in range(n) for j in range(n)])
    rows = []
    for i in range(n):
        ent = [Fr(int(M[i, j].p), int(M[i, j].q)) for j in range(n)]
        L = 1
        for e in ent:
            L = (L * e.denominator) // gcd(L, e.denominator)
        rows += [int(e * L) for e in ent]
    X, nullity = flint.fmpz_mat(n, n, rows).nullspace()
    assert nullity >= 2
    u = [Fr(int(X[i, 0])) for i in range(n)]
    g = 0
    for e in u:
        g = gcd(g, int(e))
    u = [e / g for e in u]
    v = [-sum(J[i][j] * u[j] for j in range(n)) / w for i in range(n)]
    return u, v


def extend(sp, rx, X):
    return sp + ['Z', X + 'Z'], rx + [(X + '+Z', X + 'Z'), (X + 'Z', X + '+Z')]
