"""check `stable-core-firing` independent library. Imports neither study `stable-core-firing`/Q code nor check `decoy-criterion` code.
Exact arithmetic with fractions.Fraction only: own reaction typing, Faddeev-LeVerrier charpoly, Routh array,
Sturm-sequence real-root isolation. (numpy only used in float searches elsewhere.)"""
from fractions import Fraction as Fr
import itertools

SP9 = ['M', 'Mp', 'Mpp', 'E', 'F', 'ME', 'MpE', 'MppF', 'MpF']
RX9 = ['M+E>ME', 'ME>Mp+E', 'Mp+E>MpE', 'MpE>Mpp+E', 'Mpp+F>MppF', 'MppF>Mp+F', 'Mp+F>MpF', 'MpF>M+F']
RX9R = RX9 + ['ME>M+E', 'MpE>Mp+E', 'MppF>Mpp+F', 'MpF>Mp+F']
SP6 = ['S0', 'S1', 'E', 'F', 'C1', 'C2']
RX6 = ['S0+E>C1', 'C1>S1+E', 'S1+F>C2', 'C2>S0+F']
RX6R = RX6 + ['C1>S0+E', 'C2>S1+F']
NETS = {'NINE': (SP9, RX9), 'NINE_R': (SP9, RX9R), 'ONE': (SP6, RX6), 'ONE_R': (SP6, RX6R)}

def stoich(sp, rx):
    ix = {s: i for i, s in enumerate(sp)}
    N = [[0] * len(rx) for _ in sp]; Y = [[0] * len(rx) for _ in sp]
    for j, r in enumerate(rx):
        lhs, rhs = r.split('>')
        for s in lhs.split('+'): N[ix[s]][j] -= 1; Y[ix[s]][j] += 1
        for s in rhs.split('+'): N[ix[s]][j] += 1
    return N, Y

def rank(M):
    A = [[Fr(e) for e in r] for r in M]; rk = 0; cols = len(A[0]) if A else 0
    for c in range(cols):
        piv = next((i for i in range(rk, len(A)) if A[i][c] != 0), None)
        if piv is None: continue
        A[rk], A[piv] = A[piv], A[rk]
        for i in range(len(A)):
            if i != rk and A[i][c] != 0:
                f = A[i][c] / A[rk][c]; A[i] = [a - f * b for a, b in zip(A[i], A[rk])]
        rk += 1
    return rk

def rays(net):
    """extreme rays of the flux cone, typed by hand, checked N r = 0."""
    sp, rx = NETS[net]; N, _ = stoich(sp, rx); m = len(rx)
    idx = {r: j for j, r in enumerate(rx)}
    def v(names):
        z = [0] * m
        for s in names: z[idx[s]] = 1
        return z
    if net.startswith('NINE'):
        R = [v(['M+E>ME', 'ME>Mp+E', 'Mp+F>MpF', 'MpF>M+F']), v(['Mp+E>MpE', 'MpE>Mpp+E', 'Mpp+F>MppF', 'MppF>Mp+F'])]
        if net == 'NINE_R':
            R += [v(['M+E>ME', 'ME>M+E']), v(['Mp+E>MpE', 'MpE>Mp+E']), v(['Mpp+F>MppF', 'MppF>Mpp+F']), v(['Mp+F>MpF', 'MpF>Mp+F'])]
    else:
        R = [v(['S0+E>C1', 'C1>S1+E', 'S1+F>C2', 'C2>S0+F'])]
        if net == 'ONE_R': R += [v(['S0+E>C1', 'C1>S0+E']), v(['S1+F>C2', 'C2>S1+F'])]
    for r in R: assert all(sum(N[i][j] * r[j] for j in range(m)) == 0 for i in range(len(sp)))
    return R

def flux(net, c):
    R = rays(net); m = len(R[0])
    return [sum(Fr(ci) * r[j] for ci, r in zip(c, R)) for j in range(m)]

def jac(N, Y, v, x):
    n = len(N)
    return [[sum(N[i][r] * v[r] * Y[j][r] for r in range(len(v))) / x[j] for j in range(n)] for i in range(n)]

def matmul(A, B):
    n = len(A); k = len(B[0])
    return [[sum(A[i][t] * B[t][j] for t in range(len(B)) if A[i][t] != 0) for j in range(k)] for i in range(n)]

def charpoly(A):
    """Faddeev-LeVerrier: det(lI - A) coefficients HIGH -> LOW, exact."""
    n = len(A)
    if n == 0: return [Fr(1)]
    c = [Fr(1)]; Mk = [[Fr(0)] * n for _ in range(n)]
    for k in range(1, n + 1):
        # M_k = A M_{k-1} + c_{k-1} I
        AM = matmul(A, Mk) if k > 1 else [[Fr(0)] * n for _ in range(n)]
        Mk = [[AM[i][j] + (c[-1] if i == j else 0) for j in range(n)] for i in range(n)]
        AMk = matmul(A, Mk)
        ck = -sum(AMk[i][i] for i in range(n)) / k
        c.append(ck)
    return c

def strip(p, z):
    """remove exactly z trailing zero coefficients (assert they are zero)."""
    assert all(e == 0 for e in p[len(p) - z:]), 'expected %d zero trailing coefficients' % z
    return p[:len(p) - z]

def minor(A, i):
    return [[e for b, e in enumerate(r) if b != i] for a, r in enumerate(A) if a != i]

def routh_stable(p):
    """p HIGH->LOW, leading > 0. True iff all roots in open left half plane (Routh array, strict first column)."""
    p = [Fr(e) for e in p]
    if p[0] < 0: p = [-e for e in p]
    if any(e <= 0 for e in p): return False
    n = len(p) - 1
    r0 = p[0::2]; r1 = p[1::2]
    rows = [r0, r1]
    for _ in range(n - 1):
        a, b = rows[-2], rows[-1]
        if b[0] == 0: return False
        nr = []
        for j in range(len(a) - 1):
            bj1 = b[j + 1] if j + 1 < len(b) else Fr(0)
            nr.append((b[0] * a[j + 1] - a[0] * bj1) / b[0])
        if not nr: nr = [Fr(0)]
        rows.append(nr)
    return all(r[0] > 0 for r in rows[:n + 1])

# ---------- polynomials over Q, LOW -> HIGH lists ----------
def ptrim(a):
    a = list(a)
    while a and a[-1] == 0: a.pop()
    return a
def padd(a, b):
    n = max(len(a), len(b)); return ptrim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)])
def pmul(a, b):
    if not a or not b: return []
    o = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): o[i + j] += x * y
    return ptrim(o)
def pscale(a, s): return ptrim([s * x for x in a])
def pdivmod(a, b):
    a = [Fr(x) for x in a]; b = ptrim(b); q = [Fr(0)] * max(len(a) - len(b) + 1, 1)
    while len(ptrim(a)) >= len(b):
        a = ptrim(a); k = len(a) - len(b); f = a[-1] / b[-1]; q[k] = f
        for j, y in enumerate(b): a[k + j] -= f * y
        a = ptrim(a)
        if not a: break
    return ptrim(q), ptrim(a)
def pmonic(a): a = ptrim(a); return [x / a[-1] for x in a]
def pgcd(a, b):
    a, b = ptrim(a), ptrim(b)
    while b: a, b = b, pdivmod(a, b)[1]
    return pmonic(a) if a else a
def pderiv(a): return ptrim([i * a[i] for i in range(1, len(a))])
def peval(a, t):
    s = Fr(0)
    for c in reversed(a): s = s * t + c
    return s
def sqfree(a):
    g = pgcd(a, pderiv(a))
    return pmonic(pdivmod(a, g)[0]) if len(g) > 1 else pmonic(a)
def sturm(a):
    s = [pmonic(a), pmonic(pderiv(a)) if len(a) > 1 else []]
    s = [x for x in s if x]
    while len(s) >= 2:
        r = pdivmod(s[-2], s[-1])[1]
        if not r: break
        s.append(pscale(r, Fr(-1)))
    return s
def nvar(seq, t):
    vals = [peval(p, t) for p in seq]; vals = [v for v in vals if v != 0]
    return sum(1 for u, w in zip(vals, vals[1:]) if (u > 0) != (w > 0))
def cauchy(a):
    a = ptrim(a); return 1 + max(abs(x / a[-1]) for x in a[:-1]) if len(a) > 1 else Fr(1)
def pos_root_intervals(a):
    """disjoint isolating intervals (lo, hi] for the positive real roots of squarefree a, via Sturm bisection."""
    a = sqfree(a)
    if len(a) <= 1: return []
    S = sturm(a); B = cauchy(a)
    out = []; stack = [(Fr(0), B)]
    while stack:
        lo, hi = stack.pop()
        k = nvar(S, lo) - nvar(S, hi)          # roots in (lo, hi]
        if k == 0: continue
        if k == 1: out.append((lo, hi)); continue
        mid = (lo + hi) / 2; stack += [(lo, mid), (mid, hi)]
    return sorted(out)

def ipoly_at_iw(p_high):
    """p (HIGH->LOW) at l = i w: return (Re, Im) as polys in w, LOW->HIGH."""
    n = len(p_high) - 1; re = [Fr(0)] * (n + 1); im = [Fr(0)] * (n + 1)
    for k, c in enumerate(p_high):
        e = n - k; ph = e % 4      # i^e
        if ph == 0: re[e] += c
        elif ph == 1: im[e] += c
        elif ph == 2: re[e] -= c
        else: im[e] -= c
    return ptrim(re), ptrim(im)
