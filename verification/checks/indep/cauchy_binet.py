"""Cauchy-Binet coefficients of the characteristic polynomial in convex parameters (independent of study `decoy-criterion` / G1 code).
a_k = (-1)^k E_k(J), J = N diag(v) Y^T diag(h); E_k(J) = sum_{|S|=k,|R|=k} det N[S,R] det Y[S,R] prod_{r in R} v_r prod_{s in S} h_s.
Polynomials: dict monomial(tuple of exponents) -> int."""
import itertools, sympy as sp
SP = ['M', 'Mp', 'Mpp', 'E', 'F', 'ME', 'MpE', 'MppF', 'MpF']
RX9 = [('M+E', 'ME'), ('ME', 'Mp+E'), ('Mp+E', 'MpE'), ('MpE', 'Mpp+E'), ('Mpp+F', 'MppF'), ('MppF', 'Mp+F'), ('Mp+F', 'MpF'), ('MpF', 'M+F')]
RXR = RX9 + [('ME', 'M+E'), ('MpE', 'Mp+E'), ('MppF', 'Mpp+F'), ('MpF', 'Mp+F')]
def net(name):
    if name == 'NINE':
        V = ['f'] + ['h' + s for s in SP]
        cyc = [([0, 1, 6, 7], None), ([2, 3, 4, 5], 'f')]
        rx = RX9
    else:
        V = ['f', 'r1', 'r2', 'r3', 'r4'] + ['h' + s for s in SP]
        cyc = [([0, 1, 6, 7], None), ([2, 3, 4, 5], 'f'), ([0, 8], 'r1'), ([2, 9], 'r2'), ([4, 10], 'r3'), ([6, 11], 'r4')]
        rx = RXR
    nv = len(V)
    flux = [dict() for _ in rx]
    for rs, var in cyc:
        m = [0] * nv
        if var: m[V.index(var)] = 1
        for r in rs:
            flux[r][tuple(m)] = flux[r].get(tuple(m), 0) + 1
    ix = {s: i for i, s in enumerate(SP)}
    N = [[0] * len(rx) for _ in SP]; Y = [[0] * len(rx) for _ in SP]
    for j, (a, b) in enumerate(rx):
        for s in a.split('+'): N[ix[s]][j] -= 1; Y[ix[s]][j] += 1
        for s in b.split('+'): N[ix[s]][j] += 1
    return V, N, Y, flux
def det(M):
    if not M: return 1
    # Laplace with zero skipping (integer, exact)
    if len(M) == 1: return M[0][0]
    t = 0
    for j, a in enumerate(M[0]):
        if a: t += (-1) ** j * a * det([row[:j] + row[j + 1:] for row in M[1:]])
    return t
def pmul(p, q):
    out = {}
    for a, x in p.items():
        for b, y in q.items():
            m = tuple(i + j for i, j in zip(a, b)); out[m] = out.get(m, 0) + x * y
    return {m: c for m, c in out.items() if c}
def padd(p, q, s=1):
    out = dict(p)
    for m, c in q.items(): out[m] = out.get(m, 0) + s * c
    return {m: c for m, c in out.items() if c}
def coeff(name, k):
    V, N, Y, flux = net(name); nv = len(V); n, nr = len(N), len(N[0])
    out = {}
    hoff = nv - n
    for S in itertools.combinations(range(n), k):
        for R in itertools.combinations(range(nr), k):
            dy = det([[Y[s][r] for r in R] for s in S])
            if not dy: continue
            dn = det([[N[s][r] for r in R] for s in S])
            if not dn: continue
            m = [0] * nv
            for s in S: m[hoff + s] = 1
            p = {tuple(m): (-1) ** k * dn * dy}
            for r in R: p = pmul(p, flux[r])
            out = padd(out, p)
    return V, out
