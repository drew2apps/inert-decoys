"""check `index-theorem` independent exact library (no flint, no study/check `stable-core-firing` code).
Polynomials: lists of Fractions, LOW -> HIGH (index = degree).
charpoly: Faddeev-LeVerrier over Q. Root isolation: sympy Poly.intervals (exact rational isolating intervals).
nR: Routh array over Q; on a zero pivot fall back to the exact Routh-Hurwitz-free count via sympy intervals of
the Hermite/Cauchy-index form (see n_rhp)."""
from fractions import Fraction as Fr
import sympy as sp

def mats(S, rx):
    ix = {s: i for i, s in enumerate(S)}
    N = [[0] * len(rx) for _ in S]; Y = [[0] * len(rx) for _ in S]
    for j, (a, b) in enumerate(rx):
        for s in (a.split('+') if a not in ('0', '') else []): N[ix[s]][j] -= 1; Y[ix[s]][j] += 1
        for s in (b.split('+') if b not in ('0', '') else []): N[ix[s]][j] += 1
    return N, Y

def jac(N, Y, v, x):
    n, m = len(N), len(v)
    return [[sum((Fr(N[i][r]) * v[r] * Y[j][r] for r in range(m)), Fr(0)) / x[j] for j in range(n)] for i in range(n)]

def charpoly(A):
    """det(l I - A), LOW->HIGH, Faddeev-LeVerrier."""
    n = len(A)
    if n == 0: return [Fr(1)]
    c = [Fr(0)] * (n + 1); c[n] = Fr(1)
    M = [[Fr(0)] * n for _ in range(n)]
    I = [[Fr(int(i == j)) for j in range(n)] for i in range(n)]
    for k in range(1, n + 1):
        # M_k = A M_{k-1} + c_{n-k+1} I
        AM = [[sum((A[i][t] * M[t][j] for t in range(n) if M[t][j]), Fr(0)) for j in range(n)] for i in range(n)] if k > 1 else [[Fr(0)] * n for _ in range(n)]
        M = [[AM[i][j] + c[n - k + 1] * I[i][j] for j in range(n)] for i in range(n)]
        AMk = [[sum((A[i][t] * M[t][j] for t in range(n) if M[t][j]), Fr(0)) for j in range(n)] for i in range(n)]
        c[n - k] = -sum(AMk[i][i] for i in range(n)) / k
    return c

def minor(A, i): return [[e for b, e in enumerate(r) if b != i] for a, r in enumerate(A) if a != i]

def strip(p):
    k = 0
    while k < len(p) and p[k] == 0: k += 1
    return k, p[k:]

def pmul(a, b):
    if not a or not b: return []
    o = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): o[i + j] += x * y
    return o
def padd(a, b):
    o = [Fr(0)] * max(len(a), len(b))
    for i, x in enumerate(a): o[i] += x
    for i, x in enumerate(b): o[i] += x
    while o and o[-1] == 0: o.pop()
    return o
def pscale(a, s): return [s * x for x in a]
def peval(a, t):
    r = Fr(0)
    for c in reversed(a): r = r * t + c
    return r

def at_iw(p):
    """p(i w) = Re(w) + i Im(w), each LOW->HIGH in w."""
    re = [Fr(0)] * len(p); im = [Fr(0)] * len(p)
    for k, a in enumerate(p):
        s = (1, 1, -1, -1)[k % 4]
        (re if k % 2 == 0 else im)[k] = s * a
    return re, im

W = sp.Symbol('w')
def to_sp(p): return sp.Poly(list(reversed([sp.Rational(c.numerator, c.denominator) for c in p])) or [0], W, domain='QQ')

def pos_sample_points(F):
    """rational points: one in every open interval of (0,inf) cut by the positive real roots of F (F != 0)."""
    k = 0
    while F[k] == 0: k += 1
    P = to_sp(F[k:])
    if P.degree() <= 0: return [Fr(1)]
    P = P.sqf_part(); assert P.eval(0) != 0
    pos = []
    for (a, b), _ in P.intervals():
        a, b = sp.Rational(a), sp.Rational(b)
        while a <= 0 <= b and a != b:
            a, b = P.refine_root(a, b, eps=(b - a) / 4)
        if b < 0 or (a == b and a < 0): continue
        pos.append((Fr(int(a.p), int(a.q)), Fr(int(b.p), int(b.q))))
    pos.sort()
    # make consecutive intervals strictly separated
    ch = True
    while ch:
        ch = False
        for k in range(len(pos) - 1):
            (a1, b1), (a2, b2) = pos[k], pos[k + 1]
            if b1 >= a2:
                ra, rb = P.refine_root(sp.Rational(a1.numerator, a1.denominator), sp.Rational(b1.numerator, b1.denominator), eps=sp.Rational(b1 - a1) / 4 if b1 > a1 else None) if b1 > a1 else (a1, b1)
                rc, rd = P.refine_root(sp.Rational(a2.numerator, a2.denominator), sp.Rational(b2.numerator, b2.denominator), eps=sp.Rational(b2 - a2) / 4) if b2 > a2 else (a2, b2)
                pos[k] = (Fr(int(sp.Rational(ra).p), int(sp.Rational(ra).q)), Fr(int(sp.Rational(rb).p), int(sp.Rational(rb).q)))
                pos[k + 1] = (Fr(int(sp.Rational(rc).p), int(sp.Rational(rc).q)), Fr(int(sp.Rational(rd).p), int(sp.Rational(rd).q)))
                ch = True
    if pos and pos[0][0] <= 0: raise RuntimeError('interval touches 0')
    pts = []; prev = Fr(0)
    for a, b in pos:
        pts.append((prev + a) / 2); prev = b
    pts.append(prev + 1)
    for t in pts: assert t > 0 and P.eval(sp.Rational(t.numerator, t.denominator)) != 0
    for i in range(len(pts) - 1): assert pts[i] < pts[i + 1]
    return pts

def decide(P, R):
    """exact: does Phi(iw) = P(iw)/R(iw) enter the open second quadrant for some w > 0?  P, R LOW->HIGH reduced.
    Returns (fires, w_witness)."""
    Pr, Pi = at_iw(P); Rr, Ri = at_iw(R)
    U = padd(pmul(Pr, Rr), pmul(Pi, Ri))                 # Re(P conj R)
    V = padd(pmul(Pi, Rr), pscale(pmul(Pr, Ri), -1))     # Im(P conj R) = w * Vq
    assert not V or V[0] == 0
    Vq = V[1:] if V else []
    if not U and not Vq: return None, None   # degenerate
    if not Vq or not U:
        return False, None
    F = pmul(U, Vq)
    for t in pos_sample_points(F):
        if peval(Vq, t) > 0 and peval(U, t) < 0: return True, t
    return False, None

def routh_nrhp(p):
    """number of RHP roots of p (LOW->HIGH, p[0] != 0 assumed) via Routh array; None on zero pivot."""
    a = list(reversed(p))  # HIGH->LOW
    if a[0] < 0: a = [-c for c in a]
    n = len(a) - 1
    r1 = a[0::2]; r2 = a[1::2]
    first = [r1[0]]
    rows = [r1, r2]
    for k in range(n):
        top, bot = rows[-2], rows[-1]
        if not bot or bot[0] == 0: return None
        first.append(bot[0])
        new = []
        for j in range(len(top) - 1):
            b = bot[j + 1] if j + 1 < len(bot) else Fr(0)
            new.append((bot[0] * top[j + 1] - top[0] * b) / bot[0])
        while len(new) < 1: new.append(Fr(0))
        rows.append(new)
        if len(first) == n + 1: break
    first = first[:n + 1]
    if any(f == 0 for f in first): return None
    return sum(1 for i in range(len(first) - 1) if (first[i] > 0) != (first[i + 1] > 0))

def n_rhp(p):
    k = routh_nrhp(p)
    if k is not None: return k
    import mpmath
    mpmath.mp.dps = 80
    rts = mpmath.polyroots([mpmath.mpf(c.numerator) / c.denominator for c in reversed(p)], maxsteps=400, extraprec=400)
    assert min(abs(mpmath.re(r)) for r in rts) > mpmath.mpf(10) ** -30, 'root on/near axis'
    return sum(1 for r in rts if mpmath.re(r) > 0)

def has_imag_root(p):
    """exact: does p (LOW->HIGH) have a root on the imaginary axis (incl. 0)?"""
    if p[0] == 0: return True
    re, im = at_iw(p)
    while im and im[-1] == 0: im.pop()
    while re and re[-1] == 0: re.pop()
    if not im: return to_sp(re).count_roots() > 0
    if not re: return True
    g = sp.gcd(to_sp(re), to_sp(im))
    return g.degree() > 0 and g.count_roots() > 0

def phi_parts(P, R, w):
    Pr, Pi = at_iw(P); Rr, Ri = at_iw(R)
    pr, pi, rr, ri = peval(Pr, w), peval(Pi, w), peval(Rr, w), peval(Ri, w)
    den = rr * rr + ri * ri
    return (pr * rr + pi * ri) / den, (pi * rr - pr * ri) / den

def extended_check(S, N, Y, x, v, X, w, P, R):
    """from Q2 at w: alpha, beta; realise binder X + Z <-> XZ from reactions; chi_ext = l^(c+1) * (l^2+w^2) * rest;
    returns dict(div, rest_nR, re_dl_dalpha, q1)"""
    a, b = phi_parts(P, R, w); assert a < 0 < b
    beta = w * (-a) / b; alpha = b * (beta ** 2 + w ** 2) / w
    i = S.index(X); xX = x[i]
    kon = beta / (3 * xX); koff = beta - kon * xX; z = alpha / kon; xz = kon * xX * z / koff
    n, m = len(S), len(v)
    N2 = [list(r) + [0, 0] for r in N] + [[0] * (m + 2) for _ in range(2)]
    Y2 = [list(r) + [0, 0] for r in Y] + [[0] * (m + 2) for _ in range(2)]
    N2[i][m] -= 1; N2[n][m] -= 1; N2[n + 1][m] += 1; Y2[i][m] = 1; Y2[n][m] = 1
    N2[i][m + 1] += 1; N2[n][m + 1] += 1; N2[n + 1][m + 1] -= 1; Y2[n + 1][m + 1] = 1
    x2 = list(x) + [z, xz]; v2 = list(v) + [kon * xX * z, koff * xz]
    assert all(sum(N2[r][c] * v2[c] for c in range(m + 2)) == 0 for r in range(n + 2))
    zc, chi = strip(charpoly(jac(N2, Y2, v2, x2)))
    q1 = padd(pmul([beta, Fr(1)], P), pscale(R, alpha))
    # divide chi by l^2 + w^2
    num = list(chi); dq = [w * w, Fr(0), Fr(1)]; quo = [Fr(0)] * (len(num) - 2)
    for k in range(len(num) - 1, 1, -1):
        c = num[k]; quo[k - 2] = c
        num[k] -= c; num[k - 2] -= c * w * w
    div = all(e == 0 for e in num)
    # Re dl/dalpha at iw = Re(-R(iw)/chi'(iw))
    d = [k * chi[k] for k in range(1, len(chi))]
    Rr, Ri = at_iw(R); Dr, Di = at_iw(d)
    nr, ni, dr, di = peval(Rr, w), peval(Ri, w), peval(Dr, w), peval(Di, w)
    re_dl = -(nr * dr + ni * di) / (dr * dr + di * di)
    return dict(div=div, zeros=zc, q1=(q1 == chi), rest_nR=n_rhp(quo), re_dl=re_dl, alpha=alpha, beta=beta, kon=kon,
                bound_ratio=xz / xX)
