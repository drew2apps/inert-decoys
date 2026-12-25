"""Exact tools for the n-site sequential distributive cycle (mass action).

Convex parameters: a positive steady state x and a steady-state flux vector v (N v = 0, v > 0) determine the rate
constants k_r = v_r / x^{y_r}. Then J = N diag(v) Y^T diag(1/x). Varying one coordinate h_j = 1/x_j with v fixed
gives a positive-rate family with a moving steady state; every characteristic-polynomial coefficient is affine in h_j
(h_j scales column j of J).
"""
from fractions import Fraction as Fr
from flint import fmpq_mat, fmpq, fmpq_poly, fmpz

def nsite(n, rev=()):
    """rev: set of complex names whose unbinding reaction is present ('M0E', 'M1F', ...); 'all' for every complex."""
    sp = [f'M{i}' for i in range(n + 1)] + ['E', 'F'] + [f'M{i}E' for i in range(n)] + [f'M{i}F' for i in range(1, n + 1)]
    if rev == 'all':
        rev = set([f'M{i}E' for i in range(n)] + [f'M{i}F' for i in range(1, n + 1)])
    rx = []  # (reactant dict, product dict, label, site, kind)
    for i in range(n):
        c = f'M{i}E'
        rx.append(({f'M{i}': 1, 'E': 1}, {c: 1}, f'bE{i}', i, 'bind'))
        rx.append(({c: 1}, {f'M{i+1}': 1, 'E': 1}, f'cE{i}', i, 'cat'))
        if c in rev: rx.append(({c: 1}, {f'M{i}': 1, 'E': 1}, f'uE{i}', i, 'unbind'))
    for i in range(n, 0, -1):
        c = f'M{i}F'
        rx.append(({f'M{i}': 1, 'F': 1}, {c: 1}, f'bF{i}', i, 'bind'))
        rx.append(({c: 1}, {f'M{i-1}': 1, 'F': 1}, f'cF{i}', i, 'cat'))
        if c in rev: rx.append(({c: 1}, {f'M{i}': 1, 'F': 1}, f'uF{i}', i, 'unbind'))
    return dict(n=n, sp=sp, rx=rx, idx={s: j for j, s in enumerate(sp)})

def matrices(net):
    m, R = len(net['sp']), len(net['rx'])
    Y = [[0] * R for _ in range(m)]; N = [[0] * R for _ in range(m)]
    for r, (a, b, *_ ) in enumerate(net['rx']):
        for s, c in a.items(): Y[net['idx'][s]][r] += c; N[net['idx'][s]][r] -= c
        for s, c in b.items(): N[net['idx'][s]][r] += c
    return Y, N

def rates(net, x, v):
    k = []
    for r, (a, *_ ) in enumerate(net['rx']):
        mono = Fr(1)
        for s, c in a.items(): mono *= Fr(x[net['idx'][s]]) ** c
        k.append(Fr(v[r]) / mono)
    return k

def rhs(net, x, k):
    m = len(net['sp']); f = [Fr(0)] * m
    for r, (a, b, *_ ) in enumerate(net['rx']):
        rate = Fr(k[r])
        for s, c in a.items(): rate *= Fr(x[net['idx'][s]]) ** c
        for s, c in a.items(): f[net['idx'][s]] -= c * rate
        for s, c in b.items(): f[net['idx'][s]] += c * rate
    return f

def jac(net, x, k):
    m = len(net['sp']); J = [[Fr(0)] * m for _ in range(m)]
    for r, (a, b, *_ ) in enumerate(net['rx']):
        for s, c in a.items():  # derivative of rate wrt species s
            d = Fr(k[r]) * c * Fr(x[net['idx'][s]]) ** (c - 1)
            for s2, c2 in a.items():
                if s2 != s: d *= Fr(x[net['idx'][s2]]) ** c2
            j = net['idx'][s]
            for s3, c3 in a.items(): J[net['idx'][s3]][j] -= c3 * d
            for s3, c3 in b.items(): J[net['idx'][s3]][j] += c3 * d
    return J

def charpoly_full(J):
    """coefficients of det(lambda I - J), highest first, exact Fractions."""
    M = fmpq_mat([[fmpq(Fr(e).numerator, Fr(e).denominator) for e in row] for row in J])
    p = M.charpoly()
    co = [Fr(int(c.p), int(c.q)) for c in p.coeffs()]  # low to high
    return co[::-1]

def reduced(cofull, c):
    """strip c zero roots (conservation laws); return [1, a1, ..., as]."""
    assert all(z == 0 for z in cofull[len(cofull) - c:]), 'conservation zeros not exact'
    return cofull[:len(cofull) - c]

def hurwitz(a):
    """a = [1, a1, ..., as]; returns [H1..Hs] (exact)."""
    s = len(a) - 1
    def coef(i): return a[i] if 0 <= i <= s else Fr(0)
    Hs = []
    for k in range(1, s + 1):
        M = fmpq_mat([[fmpq(coef(2 * (col + 1) - (row + 1)).numerator, coef(2 * (col + 1) - (row + 1)).denominator)
                       for col in range(k)] for row in range(k)])
        d = M.det(); Hs.append(Fr(int(d.p), int(d.q)))
    return Hs

def site_fluxes(net, f):
    """steady-state flux for irreversible/reversible cycle: per site i, phosphorylation net flux f[i] =
    dephosphorylation net flux. Unbinding fluxes given separately via u dict {label: value}; binding flux = cat + unbind."""
    return f
