"""Independent verifier. Uses only the Python standard library (fractions) and mpmath; it shares no code with the
generators (no numpy, scipy, flint, sympy). Input: the extracted network (species, reactions with alpha, nu, k) and a
certificate object. Every function returns True only if the certificate is proved correct.

Mathematical content checked here vs. quoted:
 farkas checked: z^T N >= 0 and != 0. Consequence (elementary): d/dt (z.x) > 0 at every positive x, for all k.
 witness checked: both points positive, distinct, steady for the same positive k, difference in im N.
 degree checked: w > 0 conservation law; UNSAT of "a siphon that contains no listed conservation-law support"
 (own DPLL); v > 0, N v = 0; sign det M(x, v) = (-1)^(s+1) with M built from the reduced row echelon
 form of the left kernel. Quoted: Conradi-Feliu-Mincheva-Wiuf 2017 Thm 1; Angeli-De Leenheer-Sontag
 2007 (siphons and boundary steady states).
 krawczyk checked with mpmath interval arithmetic: the box contains exactly one zero of G.
"""
from fractions import Fraction as Fr
from functools import reduce
import operator


def network(rec, variant='published'):
    R = rec['structural']['reactions'] if (variant == 'structural' and 'structural' in rec) else rec['reactions']
    n = len(rec['species']); r = len(R)
    Y = [[0] * r for _ in range(n)]; N = [[Fr(0)] * r for _ in range(n)]
    for j, x in enumerate(R):
        for v, e in x['alpha'].items():
            Y[int(v)][j] = int(e)
        for v, c in x['nu'].items():
            N[int(v)][j] = Fr(c)
    return n, r, Y, N, [Fr(x['k']) for x in R]


def rref(rows, ncols):
    A = [list(r) for r in rows]; piv = []; row = 0
    for c in range(ncols):
        p = next((i for i in range(row, len(A)) if A[i][c] != 0), None)
        if p is None:
            continue
        A[row], A[p] = A[p], A[row]
        inv = 1 / A[row][c]; A[row] = [a * inv for a in A[row]]
        for i in range(len(A)):
            if i != row and A[i][c] != 0:
                f = A[i][c]; A[i] = [a - f * b for a, b in zip(A[i], A[row])]
        piv.append(c); row += 1
        if row == len(A):
            break
    return A[:row], piv


def left_kernel_rref(n, r, N):
    """reduced row echelon basis of {w : w^T N = 0} and its pivot columns"""
    NT = [[N[i][j] for i in range(n)] for j in range(r)]
    R, piv = rref(NT, n)
    free = [c for c in range(n) if c not in piv]
    basis = []
    for f in free:
        v = [Fr(0)] * n; v[f] = Fr(1)
        for i, p in enumerate(piv):
            v[p] = -R[i][f]
        basis.append(v)
    W, wp = rref(basis, n) if basis else ([], [])
    return W, wp


def det(M):
    A = [list(r) for r in M]; n = len(A); d = Fr(1)
    for c in range(n):
        p = next((i for i in range(c, n) if A[i][c] != 0), None)
        if p is None:
            return Fr(0)
        if p != c:
            A[c], A[p] = A[p], A[c]; d = -d
        d *= A[c][c]; inv = 1 / A[c][c]
        for i in range(c + 1, n):
            if A[i][c] != 0:
                f = A[i][c] * inv
                A[i] = [a - f * b for a, b in zip(A[i], A[c])]
    return d


def mono(x, Y, j):
    return reduce(operator.mul, (x[i] ** Y[i][j] for i in range(len(x)) if Y[i][j]), Fr(1))


def rhs(n, r, Y, N, k, x):
    m = [k[j] * mono(x, Y, j) for j in range(r)]
    return [sum((N[i][j] * m[j] for j in range(r) if N[i][j] != 0), Fr(0)) for i in range(n)]


# ---------------- certificates ----------------
def check_farkas(net, z):
    n, r, Y, N, k = net; z = [Fr(c) for c in z]
    zN = [sum((z[i] * N[i][j] for i in range(n)), Fr(0)) for j in range(r)]
    return len(z) == n and all(c >= 0 for c in zN) and any(c > 0 for c in zN)


def check_witness(net, x, x2, k):
    n, r, Y, N, _ = net; x = [Fr(c) for c in x]; x2 = [Fr(c) for c in x2]; k = [Fr(c) for c in k]
    if len(x) != n or len(x2) != n or len(k) != r or x == x2:
        return False
    if any(c <= 0 for c in x + x2 + k):
        return False
    if any(c != 0 for c in rhs(n, r, Y, N, k, x)) or any(c != 0 for c in rhs(n, r, Y, N, k, x2)):
        return False
    W, _ = left_kernel_rref(n, r, N)
    return all(sum((w[i] * (x2[i] - x[i]) for i in range(n)), Fr(0)) == 0 for w in W)


def dpll(clauses, nvars):
    """tiny DPLL; clauses are lists of nonzero ints. Returns True if satisfiable."""
    import sys
    sys.setrecursionlimit(100000)

    def solve(cls, assign):
        cls = list(cls)
        while True:
            unit = None; new = []
            for c in cls:
                c2 = []; sat = False
                for lit in c:
                    v = assign.get(abs(lit))
                    if v is None:
                        c2.append(lit)
                    elif (lit > 0) == v:
                        sat = True; break
                if sat:
                    continue
                if not c2:
                    return False
                if len(c2) == 1 and unit is None:
                    unit = c2[0]
                new.append(c2)
            cls = new
            if unit is None:
                break
            assign[abs(unit)] = unit > 0
        if not cls:
            return True
        lit = min(cls, key=len)[0]
        for val in (lit > 0, not (lit > 0)):
            a2 = dict(assign); a2[abs(lit)] = val
            if solve(cls, a2):
                return True
        return False
    return solve(clauses, {})


def check_no_boundary(net, w, laws):
    """w: positive conservation law; laws: list of dicts {species index: coefficient}, each a nonnegative
    conservation law. Proves: every siphon contains the support of one of the laws."""
    n, r, Y, N, k = net
    w = [Fr(c) for c in w]
    if len(w) != n or any(c <= 0 for c in w) or any(sum((w[i] * N[i][j] for i in range(n)), Fr(0)) != 0 for j in range(r)):
        return False
    supports = []
    for law in laws:
        v = [Fr(0)] * n
        for i, c in law.items():
            v[int(i)] = Fr(c)
        if any(c < 0 for c in v) or not any(c > 0 for c in v):
            return False
        if any(sum((v[i] * N[i][j] for i in range(n)), Fr(0)) != 0 for j in range(r)):
            return False
        supports.append([i for i in range(n) if v[i] > 0])
    clauses = [[i + 1 for i in range(n)]]
    for j in range(r):
        react = [i for i in range(n) if Y[i][j] > 0]
        prod = [i for i in range(n) if Y[i][j] + N[i][j] > 0]
        for i in prod:
            if i not in react:
                clauses.append([-(i + 1)] + [l + 1 for l in react])
    for s in supports:
        clauses.append([-(i + 1) for i in s])
    return not dpll(clauses, n)


def detM(net, x, v):
    n, r, Y, N, _ = net
    W, piv = left_kernel_rref(n, r, N)
    prow = {p: a for a, p in enumerate(piv)}
    M = []
    for i in range(n):
        if i in prow:
            M.append(list(W[prow[i]]))
        else:
            row = [Fr(0)] * n
            for j in range(r):
                if N[i][j] != 0:
                    cv = N[i][j] * v[j]
                    for l in range(n):
                        if Y[l][j]:
                            row[l] += cv * Y[l][j] / x[l]
            M.append(row)
    return det(M), n - len(W)


def check_degree(net, x, v, w, laws):
    n, r, Y, N, _ = net; x = [Fr(c) for c in x]; v = [Fr(c) for c in v]
    if len(x) != n or len(v) != r or any(c <= 0 for c in x + v):
        return False
    if any(sum((N[i][j] * v[j] for j in range(r)), Fr(0)) != 0 for i in range(n)):
        return False
    if not check_no_boundary(net, w, laws):
        return False
    d, s = detM(net, x, v)
    return d != 0 and ((d > 0) == ((s + 1) % 2 == 0))


def check_krawczyk(net, k, T, center, rel, dps=60):
    """mpmath interval Krawczyk for G(x) = (f_i (non-pivot i); W x - T). center: decimal strings; box = c (1 +- rel)."""
    import mpmath as mp
    from mpmath import iv
    mp.mp.dps = dps; iv.dps = dps
    n, r, Y, N, _ = net; k = [Fr(c) for c in k]; T = [Fr(c) for c in T]
    W, piv = left_kernel_rref(n, r, N)
    if not (0 < Fr(str(rel)) < 1) or len(k) != r or len(center) != n or len(T) != len(W) or any(c <= 0 for c in k):
        return False
    prow = {p: a for a, p in enumerate(piv)}
    I = lambda q: iv.mpf(q.numerator) / iv.mpf(q.denominator)

    def FJ(X):
        mon = []
        for j in range(r):
            m = I(k[j])
            for i in range(n):
                if Y[i][j]:
                    m = m * X[i] ** Y[i][j]
            mon.append(m)
        F = []; J = [[iv.mpf(0)] * n for _ in range(n)]
        for i in range(n):
            if i in prow:
                a = prow[i]; acc = -I(T[a])
                for l in range(n):
                    if W[a][l] != 0:
                        acc = acc + I(W[a][l]) * X[l]; J[i][l] = I(W[a][l])
                F.append(acc)
            else:
                acc = iv.mpf(0)
                for j in range(r):
                    if N[i][j] != 0:
                        acc = acc + I(N[i][j]) * mon[j]
                        for l in range(n):
                            if Y[l][j]:
                                d = I(k[j]) * Y[l][j]
                                for q in range(n):
                                    e = Y[q][j] - (1 if q == l else 0)
                                    if e:
                                        d = d * X[q] ** e
                                J[i][l] = J[i][l] + I(N[i][j]) * d
                F.append(acc)
        return F, J
    c = [mp.mpf(s) for s in center]
    if any(v <= 0 for v in c):
        return False
    y = [iv.mpf(v) for v in c]
    X = [iv.mpf([v * (1 - mp.mpf(rel)), v * (1 + mp.mpf(rel))]) for v in c]
    Fy, Jy = FJ(y); _, JX = FJ(X)
    C = mp.inverse(mp.matrix([[Jy[i][j].mid for j in range(n)] for i in range(n)]))
    for i in range(n):
        Ki = y[i] - sum((iv.mpf(C[i, j]) * Fy[j] for j in range(n)), iv.mpf(0))
        for j in range(n):
            a = (1 if i == j else 0) - sum((iv.mpf(C[i, l]) * JX[l][j] for l in range(n)), iv.mpf(0))
            Ki = Ki + a * (X[j] - y[j])
        if not (Ki.a > X[i].a and Ki.b < X[i].b):
            return False
    return True


def witness_nondegenerate(net, x, x2, k):
    """det M != 0 at both points (M as in detM, with flux v = k o x^Y): both steady states are isolated in the class.
    A witness that fails this is two points of a continuum of steady states and is NOT counted as multistationarity."""
    n, r, Y, N, _ = net; x = [Fr(c) for c in x]; x2 = [Fr(c) for c in x2]; k = [Fr(c) for c in k]
    for p in (x, x2):
        v = [k[j] * mono(p, Y, j) for j in range(r)]
        if detM(net, p, v)[0] == 0:
            return False
    return True
