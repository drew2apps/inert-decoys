"""Closed form of the reduced determinant of the sequential distributive n-site cycle (irreversible binding).

Species: M0..Mn, E, F, C_k = M_kE (k=0..n-1), D_k = M_kF (k=1..n).
Claim (Theorem A): with h = 1/x and one flux phi_i per site, the coefficient of prod_{j in S} h_j in
a_s = (-1)^s E_s(J), s = 3n, equals (prod phi_i^3) * c_T, T = complement of S (|T| = 3), where
c_T = det W[:,T] * det Z[T,:], W = conservation-law matrix (substrate, E, F totals), Z = basis of the right kernel
of the unit-flux matrix K = N Y^T (rows z_j = P_{k(j)} w_j, P_k = I + k (0,1,-1)^T e_1^T).
This script builds c_T from the formula and compares with an independent expansion.
Usage: python3 -I nsite_closed_form.py NMAX  [compares with an own Bareiss expansion for n <= 3]
"""
import itertools, sys, os, json
from fractions import Fraction

def species(n):
    return [f'M{i}' for i in range(n+1)] + ['E', 'F'] + [f'M{k}E' for k in range(n)] + [f'M{k}F' for k in range(1, n+1)]

def wz(n):
    """w_j (law vector) and z_j (kernel row) for each species."""
    W, Z = {}, {}
    for i in range(n+1):
        W[f'M{i}'] = (1, 0, 0); Z[f'M{i}'] = (1, i, -i)
    W['E'] = (0, 1, 0); Z['E'] = (0, 1, 0)
    W['F'] = (0, 0, 1); Z['F'] = (0, 0, 1)
    for k in range(n):
        W[f'M{k}E'] = (1, 1, 0); Z[f'M{k}E'] = (1, k+1, -k)
    for k in range(1, n+1):
        W[f'M{k}F'] = (1, 0, 1); Z[f'M{k}F'] = (1, k, -k+1)
    return W, Z

def det3(a, b, c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1]) - a[1]*(b[0]*c[2]-b[2]*c[0]) + a[2]*(b[0]*c[1]-b[1]*c[0]))

def cT(n):
    sp = species(n); W, Z = wz(n); out = {}
    for T in itertools.combinations(sp, 3):
        # det W[:,T] uses columns w_j; det Z[T,:] uses rows z_j: both det3 of the three vectors
        v = det3(*[W[t] for t in T]) * det3(*[Z[t] for t in T])
        if v: out[frozenset(T)] = v
    return out

def unit_K(n):
    sp = species(n); ix = {s: i for i, s in enumerate(sp)}; m = len(sp)
    rx = []
    for k in range(n):
        rx += [({f'M{k}': 1, 'E': 1}, {f'M{k}E': 1}), ({f'M{k}E': 1}, {f'M{k+1}': 1, 'E': 1}),
               ({f'M{k+1}': 1, 'F': 1}, {f'M{k+1}F': 1}), ({f'M{k+1}F': 1}, {f'M{k}': 1, 'F': 1})]
    K = [[0]*m for _ in range(m)]
    for a, b in rx:
        net = {}
        for s, c in a.items(): net[s] = net.get(s, 0) - c
        for s, c in b.items(): net[s] = net.get(s, 0) + c
        for s, c in net.items():
            for t, y in a.items(): K[ix[s]][ix[t]] += c*y
    return sp, K

def det_frac(M):
    M = [[Fraction(x) for x in r] for r in M]; n = len(M); d = Fraction(1)
    for k in range(n):
        p = next((i for i in range(k, n) if M[i][k] != 0), None)
        if p is None: return Fraction(0)
        if p != k: M[k], M[p] = M[p], M[k]; d = -d
        d *= M[k][k]
        for i in range(k+1, n):
            f = M[i][k]/M[k][k]
            if f:
                for j in range(k, n): M[i][j] -= f*M[k][j]
    return d

if __name__ == '__main__':
    NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    rep = {}
    for n in range(1, NMAX+1):
        c = cT(n); sp = species(n); s = 3*n
        neg = sum(1 for v in c.values() if v < 0)
        r = dict(terms=len(c), negative=neg)
        # own expansion: (-1)^s det K[S,S] for all S (n <= 3 only: cost)
        if n <= 3:
            _, K = unit_K(n); m = len(sp); bad = 0
            for S in itertools.combinations(range(m), s):
                d = (-1)**s * det_frac([[K[i][j] for j in S] for i in S])
                T = frozenset(sp[j] for j in range(m) if j not in S)
                if d != c.get(T, 0): bad += 1
            r['own_bareiss_mismatches'] = bad
        rep[n] = r
        print(n, r, flush=True)
    json.dump(rep, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'nsite_closed_form.json'), 'w'), indent=1)
