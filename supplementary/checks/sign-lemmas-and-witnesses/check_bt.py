"""check `sign-lemmas-and-witnesses` H4: independent Bogdanov-Takens (a, b) and exact first Lyapunov coefficient l1 for a core network plus an
inert binder X + Z <-> XZ. Own code: Fractions only (+ flint for core char polys), elimination coordinates from the
RREF of the conservation laws (study `sign-lemmas-and-witnesses` uses an orthogonal projection onto im N). Kuznetsov's formulas:
BT: A q0 = 0, A q1 = q0, A^T p1 = 0, A^T p0 = p1, <p0,q0> = <p1,q1> = 1, <p0,q1> = <p1,q0> = 0,
 a = 1/2 <p1, B(q0,q0)>, b = <p0, B(q0,q0)> + <p1, B(q0,q1)> (Elements of Applied Bif. Theory, 3rd ed, 8.4)
Hopf: A q = iw q, A^T p = -iw p, <p,q> = 1 (<p,q> = conj(p).q), C = 0 (at most bimolecular),
 l1 = 1/(2w) Re[ -2 <p, B(q, A^-1 B(q,qb))> + <p, B(qb, (2iw - A)^-1 B(q,q))> ] exactly, w rational."""
from fractions import Fraction as Fr
import flint
def stoich(sp, rx):
    ix = {s: i for i, s in enumerate(sp)}; n = len(sp)
    N = [[0] * len(rx) for _ in sp]; Y = [[0] * len(rx) for _ in sp]
    for j, (a, b) in enumerate(rx):
        for s in a.split('+'): N[ix[s]][j] -= 1; Y[ix[s]][j] += 1
        for s in b.split('+'): N[ix[s]][j] += 1
    return N, Y
def rref(M):
    M = [[Fr(e) for e in r] for r in M]; piv = []; r = 0
    rows, cols = len(M), len(M[0]) if M else 0
    for c in range(cols):
        p = next((i for i in range(r, rows) if M[i][c] != 0), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]; pv = M[r][c]; M[r] = [e / pv for e in M[r]]
        for i in range(rows):
            if i != r and M[i][c] != 0:
                f = M[i][c]; M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        piv.append(c); r += 1
        if r == rows: break
    return M[:r], piv
def nullspace(M):
    R, piv = rref(M); n = len(M[0]); free = [c for c in range(n) if c not in piv]; out = []
    for f in free:
        v = [Fr(0)] * n; v[f] = Fr(1)
        for row, pc in zip(R, piv): v[pc] = -row[f]
        out.append(v)
    return out
def solve(A, b):  # one solution of A x = b (consistent), free variables 0
    M = [list(r) + [bb] for r, bb in zip(A, b)]; R, piv = rref(M); n = len(A[0])
    assert n not in piv, 'inconsistent'
    x = [Fr(0)] * n
    for row, pc in zip(R, piv): x[pc] = row[n]
    return x
T = lambda M: [list(c) for c in zip(*M)]
mv = lambda M, v: [sum(a * b for a, b in zip(r, v)) for r in M]
dot = lambda u, v: sum(a * b for a, b in zip(u, v))
class System:
    def __init__(s, sp, rx, k, x):
        s.sp, s.rx = sp, rx; s.k = [Fr(e) for e in k]; s.x = [Fr(e) for e in x]
        s.N, s.Y = stoich(sp, rx); n, nr = len(sp), len(rx)
        s.v = [s.k[r] * __import__('math').prod([s.x[i] ** s.Y[i][r] for i in range(n)]) for r in range(nr)]
        assert all(dot(s.N[i], s.v) == 0 for i in range(n)), 'not a steady state'
        s.J = [[sum(s.N[i][r] * s.v[r] * s.Y[j][r] / s.x[j] for r in range(nr)) for j in range(n)] for i in range(n)]
        Z, piv = rref(nullspace(T(s.N)))   # conservation laws (rows), RREF
        s.elim = piv; s.keep = [i for i in range(n) if i not in piv]; s.c = len(piv)
        # tangent map L: y (keep coords) -> dx (full), dx_elim = -Z_keep y
        s.L = [[Fr(0)] * len(s.keep) for _ in range(n)]
        for a, i in enumerate(s.keep): s.L[i][a] = Fr(1)
        for row, pc in zip(Z, piv):
            for a, i in enumerate(s.keep): s.L[pc][a] = -row[i]
        s.A = [[dot(s.J[i], [s.L[j][a] for j in range(n)]) for a in range(len(s.keep))] for i in s.keep]
    def Bfull(s, u, w):  # second derivative of the mass-action field, bilinear, works for complex tuples too
        n = len(s.sp); out = [0] * n
        for r in range(len(s.rx)):
            ys = [i for i in range(n) for _ in range(s.Y[i][r])]
            if len(ys) != 2: continue
            a, b = ys; val = s.k[r] * (u[a] * w[b] + u[b] * w[a])
            for i in range(n):
                if s.N[i][r]: out[i] += s.N[i][r] * val
        return out
    def Bred(s, u, w):
        U = mv(s.L, u); W = mv(s.L, w); f = s.Bfull(U, W); return [f[i] for i in s.keep]
def bt(S):
    A = S.A; At = T(A)
    q0 = nullspace(A); assert len(q0) == 1, 'geometric multiplicity'; q0 = q0[0]
    q1 = solve(A, q0)
    p1 = nullspace(At); assert len(p1) == 1; p1 = p1[0]
    p0 = solve(At, p1)
    c = dot(p0, q0); assert c != 0, 'not a Jordan block of size exactly 2'
    p0 = [e / c for e in p0]; p1 = [e / c for e in p1]
    q1 = [a - dot(p0, q1) * b for a, b in zip(q1, q0)]
    assert dot(p1, q1) == 1 and dot(p0, q1) == 0 and dot(p1, q0) == 0 and dot(p0, q0) == 1
    # normalise q0 in species space: first nonzero component of L q0 equals 1 (makes a, b comparable)
    Q = mv(S.L, q0); s0 = next(e for e in Q if e != 0)
    q0 = [e / s0 for e in q0]; q1 = [e / s0 for e in q1]; p0 = [e * s0 for e in p0]; p1 = [e * s0 for e in p1]
    B00 = S.Bred(q0, q0); B01 = S.Bred(q0, q1)
    a = dot(p1, B00) / 2; b = dot(p0, B00) + dot(p1, B01)
    return a, b
# --- complex rationals as pairs
class C:
    __slots__ = ('r', 'i')
    def __init__(s, r, i=0): s.r, s.i = Fr(r), Fr(i)
    def __add__(s, o): o = o if isinstance(o, C) else C(o); return C(s.r + o.r, s.i + o.i)
    __radd__ = __add__
    def __sub__(s, o): o = o if isinstance(o, C) else C(o); return C(s.r - o.r, s.i - o.i)
    def __rsub__(s, o): return C(o) - s
    def __mul__(s, o): o = o if isinstance(o, C) else C(o); return C(s.r * o.r - s.i * o.i, s.r * o.i + s.i * o.r)
    __rmul__ = __mul__
    def __neg__(s): return C(-s.r, -s.i)
    def conj(s): return C(s.r, -s.i)
    def inv(s): d = s.r * s.r + s.i * s.i; return C(s.r / d, -s.i / d)
    def __truediv__(s, o): o = o if isinstance(o, C) else C(o); return s * o.inv()
    def nz(s): return s.r != 0 or s.i != 0
def crref(M):
    M = [[e if isinstance(e, C) else C(e) for e in r] for r in M]; piv = []; r = 0
    for c in range(len(M[0])):
        p = next((i for i in range(r, len(M)) if M[i][c].nz()), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]; pv = M[r][c].inv(); M[r] = [e * pv for e in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c].nz():
                f = M[i][c]; M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        piv.append(c); r += 1
        if r == len(M): break
    return M[:r], piv
def cnull(M):
    R, piv = crref(M); n = len(M[0]); free = [c for c in range(n) if c not in piv]; assert len(free) == 1, len(free)
    v = [C(0)] * n; v[free[0]] = C(1)
    for row, pc in zip(R, piv): v[pc] = -row[free[0]]
    return v
def csolve(M, b):
    R, piv = crref([list(r) + [bb] for r, bb in zip(M, b)]); n = len(M[0]); assert n not in piv and len(piv) == n
    x = [C(0)] * n
    for row, pc in zip(R, piv): x[pc] = row[n]
    return x
def l1_exact(S, w):
    w = Fr(w); A = S.A; m = len(A)
    q = cnull([[C(A[i][j]) - (C(0, w) if i == j else 0) for j in range(m)] for i in range(m)])
    p = cnull([[C(A[j][i]) + (C(0, w) if i == j else 0) for j in range(m)] for i in range(m)])
    pq = sum((pi.conj() * qi for pi, qi in zip(p, q)), C(0)); p = [e / pq.conj() for e in p]   # <p,q> = 1
    inner = lambda a, b: sum((ai.conj() * bi for ai, bi in zip(a, b)), C(0))
    qb = [e.conj() for e in q]
    t1 = S.Bred(q, csolve([[C(e) for e in r] for r in A], S.Bred(q, qb)))
    t2 = S.Bred(qb, csolve([[(C(0, 2 * w) if i == j else C(0)) - A[i][j] for j in range(m)] for i in range(m)], S.Bred(q, q)))
    val = inner(p, t2) - 2 * inner(p, t1)
    return val.r / (2 * w)
def charpoly(M):
    n = len(M); cp = flint.fmpq_mat(n, n, [flint.fmpq(e.numerator, e.denominator) for r in M for e in r]).charpoly().coeffs()
    return [Fr(int(c.p), int(c.q)) for c in cp]   # low -> high
def strip0(p):
    i = next(i for i, a in enumerate(p) if a != 0); return p[i:]
def peval(p, z):
    out = C(0)
    for a in reversed(p): out = out * z + a
    return out
def extend(sp, rx, k, x, X, alpha, beta, kon):
    i = sp.index(X); kon = Fr(kon); koff = Fr(beta) - kon * Fr(x[i]); assert kon > 0 and koff > 0
    z = Fr(alpha) / kon; xz = kon * Fr(x[i]) * z / koff
    return (sp + ['Z', X + 'Z'], rx + [(X + '+Z', X + 'Z'), (X + 'Z', X + '+Z')],
            [Fr(e) for e in k] + [kon, koff], [Fr(e) for e in x] + [z, xz])
def hopf_ab(sp, rx, k, x, X, w):
    """alpha, beta giving +-iw at this core state (Q2 formula with reduced p, r), or None"""
    S0 = System(sp, rx, k, x); i = sp.index(X)
    J = S0.J; p = strip0(charpoly(J)); Jm = [[J[a][b] for b in range(len(sp)) if b != i] for a in range(len(sp)) if a != i]
    r = strip0(charpoly(Jm)); ph = peval(p, C(0, w)) / peval(r, C(0, w))
    if not (ph.r < 0 and ph.i > 0): return None
    w = Fr(w); beta = w * (-ph.r) / ph.i; alpha = ph.i * (beta * beta + w * w) / w
    return alpha, beta
