"""check `decoy-criterion` independent library (does not import the study's qlib). Exact rationals via fractions + own Berkowitz;
python-flint used only for real-root isolation (certified balls) and as a cross-check of charpolys."""
from fractions import Fraction as Fr
import itertools

# reaction lists typed independently from the description in THEOREM.md / G1 REPORT (Huang-Ferrell dual futile cycle)
NINE_SP = ['M', 'Mp', 'Mpp', 'E', 'F', 'ME', 'MpE', 'MppF', 'MpF']
NINE_RX = ['M+E>ME', 'ME>Mp+E', 'Mp+E>MpE', 'MpE>Mpp+E', 'Mpp+F>MppF', 'MppF>Mp+F', 'Mp+F>MpF', 'MpF>M+F']
NINE_R_RX = NINE_RX + ['ME>M+E', 'MpE>Mp+E', 'MppF>Mpp+F', 'MpF>Mp+F']


def parse(sp, rx):
    ix = {s: i for i, s in enumerate(sp)}
    n, m = len(sp), len(rx)
    N = [[0] * m for _ in range(n)]
    Y = [[0] * m for _ in range(n)]
    for j, r in enumerate(rx):
        a, b = r.split('>')
        for s in a.split('+'):
            N[ix[s]][j] -= 1; Y[ix[s]][j] += 1
        for s in b.split('+'):
            N[ix[s]][j] += 1
    return N, Y


def efms(N):
    """elementary flux modes by brute force over supports (small networks only)."""
    import sympy
    m = len(N[0]); out = []
    for k in range(1, m + 1):
        for S in itertools.combinations(range(m), k):
            if any(set(e).issubset(S) for e, _ in out):
                continue
            A = sympy.Matrix([[N[i][j] for j in S] for i in range(len(N))])
            ns = A.nullspace()
            if len(ns) == 1:
                v = ns[0]
                if all(e > 0 for e in v) or all(e < 0 for e in v):
                    v = [abs(e) for e in v]
                    out.append((S, v))
    return out


def jac(N, Y, v, x):
    n, m = len(N), len(v)
    return [[sum(N[i][r] * v[r] * Y[j][r] for r in range(m)) / x[j] for j in range(n)] for i in range(n)]


def berkowitz(A):
    """charpoly det(l I - A), coefficients low -> high, exact (Fractions)."""
    n = len(A)
    if n == 0:
        return [Fr(1)]
    # standard Berkowitz via Toeplitz products
    C = [Fr(1), -A[0][0]]  # charpoly of 1x1 (high->low)
    for k in range(1, n):
        R = [A[k][j] for j in range(k)]           # row
        Cc = [A[i][k] for i in range(k)]          # column
        Ak = [row[:k] for row in A[:k]]
        a = A[k][k]
        # vector sequence: R * Ak^i * Cc
        seq = []
        vec = Cc[:]
        for i in range(k):
            seq.append(sum(R[j] * vec[j] for j in range(k)))
            vec = [sum(Ak[r][c] * vec[c] for c in range(k)) for r in range(k)]
        T = [Fr(1), -a] + [-s for s in seq]      # first column of Toeplitz (length k+2)
        newC = []
        for i in range(k + 2):
            newC.append(sum(T[i - j] * C[j] for j in range(len(C)) if 0 <= i - j < len(T)))
        C = newC
    return list(reversed(C))


def minor(A, i):
    return [[e for b, e in enumerate(r) if b != i] for a, r in enumerate(A) if a != i]


def strip(p, c):
    assert all(e == 0 for e in p[:c]), p[:c + 1]
    return p[c:]


def padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def pmul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def at_iw_polys(p):
    """p(i w) = R(w) + i I(w), returned as coefficient lists in w (low->high)."""
    R = [0] * len(p); I = [0] * len(p)
    for k, c in enumerate(p):
        s = [1, 0, -1, 0][k % 4] if k % 2 == 0 else 0
        t = [0, 1, 0, -1][k % 4]
        R[k] = c * s; I[k] = c * t
    return R, I


def peval(p, x):
    s = 0
    for c in reversed(p):
        s = s * x + c
    return s


def hurwitz_ok(co_low):
    """Exact Routh-Hurwitz: all roots in open LHP (co_low leading coefficient positive)."""
    a = [Fr(c) for c in reversed(co_low)]
    if a[0] < 0:
        a = [-c for c in a]
    n = len(a) - 1
    if any(c <= 0 for c in a):
        return False
    # Routh array
    r0 = a[0::2]; r1 = a[1::2]
    rows = [r0, r1]
    for _ in range(n - 1):
        p, q = rows[-2], rows[-1]
        if q[0] == 0:
            return False
        new = []
        for j in range(len(p) - 1):
            qq = q[j + 1] if j + 1 < len(q) else 0
            new.append((q[0] * p[j + 1] - p[0] * qq) / q[0])
        if not new:
            break
        rows.append(new)
    first = [r[0] for r in rows if r]
    return all(f > 0 for f in first) and len(first) == n + 1
