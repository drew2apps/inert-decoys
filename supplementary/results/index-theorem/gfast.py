"""Fast exact decoy decision with python-flint: P, R from fmpq_mat charpoly; F = A*Bp; positive real roots isolated
by arb (fmpz_poly.complex_roots: certified isolation, real roots returned with exact zero imaginary part);
rational sample points between roots; signs evaluated exactly. Cross-checked against check `stable-core-firing`'s Sturm route (g_check.py)."""
import flint
from fractions import Fraction as Fr
from flint import fmpq, fmpq_poly, fmpq_mat, fmpz_poly, arb

def jac(N, Y, v, x):
    n, m = len(N), len(v)
    return [[sum(N[i][r] * v[r] * Y[j][r] for r in range(m) if N[i][r] and Y[j][r]) / x[j] for j in range(n)] for i in range(n)]

def q(e): return fmpq(e.numerator, e.denominator) if isinstance(e, Fr) else fmpq(e)

def cpoly(J):
    n = len(J)
    if n == 0: return fmpq_poly([1])
    M = fmpq_mat(n, n, [q(e) for r in J for e in r]); return M.charpoly()

def strip_low(p):
    c = p.coeffs(); k = 0
    while k < len(c) and c[k] == 0: k += 1
    return k, fmpq_poly(c[k:])

def at_iw(p):
    """p(i w) = Re(w) + i Im(w) as fmpq_poly in w."""
    c = p.coeffs(); re = [0] * len(c); im = [0] * len(c)
    for k, a in enumerate(c):
        s = [1, 1, -1, -1][k % 4]
        if k % 2 == 0: re[k] = s * a
        else: im[k] = s * a
    return fmpq_poly(re), fmpq_poly(im)

def rat_below(a):  # rational strictly below ball a
    l = a.lower(); m, e = l.mid().man_exp(); return fmpq(int(m)) * fmpq(2) ** int(e) if e >= 0 else fmpq(int(m), 2 ** (-int(e)))
def rat_above(a):
    u = a.upper(); m, e = u.mid().man_exp(); return fmpq(int(m)) * fmpq(2) ** int(e) if e >= 0 else fmpq(int(m), 2 ** (-int(e)))

def samples(F):
    if F.degree() <= 0: return [fmpq(1)]
    G = F.gcd(F.derivative()); Fs = F / G if G.degree() > 0 else F
    num = Fs.numer()
    rts = []
    for r, mlt in num.complex_roots():
        if r.imag == 0:
            if r.real > 0: rts.append(r.real)
            elif not (r.real < 0): raise RuntimeError('real root ball touches 0')
    rts.sort(key=lambda a: float(a.mid()))
    pts = []
    for k, a in enumerate(rts):
        b = rat_below(a)
        if k == 0: pts.append(b / 2 if b > 0 else rat_above(a) / 4)  # below first positive root
        else:
            c = rat_above(rts[k - 1]); pts.append((c + b) / 2)
        assert pts[-1] > 0
    if rts: pts.append(rat_above(rts[-1]) * 2 + 1)
    else: pts.append(fmpq(1))
    # sanity: no sample is a root and consecutive samples separate roots
    for t in pts: assert Fs(t) != 0
    return pts

def analyse(S, N, Y, x, v, only=None):
    J = jac(N, Y, v, x)
    cl, P = strip_low(cpoly(J))
    c = P.coeffs(); p0, p1 = c[0], c[1]
    Pr, Pi = at_iw(P)
    out = dict(cl=cl, p0=p0, saddle=p0 < 0, P=P, per={})
    if cl == 0: return out
    for i, X in enumerate(S):
        if only and X not in only: continue
        Jm = [[e for b, e in enumerate(r) if b != i] for a, r in enumerate(J) if a != i]
        z, R = strip_low(cpoly(Jm))
        if z != cl - 1: continue
        rc = R.coeffs(); r0, r1 = rc[0], rc[1]; W = p1 * r0 - p0 * r1
        Rr, Ri = at_iw(R)
        A = Pr * Rr + Pi * Ri                 # Re(P conj R)
        B = Pi * Rr - Pr * Ri                 # Im(P conj R)
        Bc = B.coeffs(); assert not Bc or Bc[0] == 0
        Bp = fmpq_poly(Bc[1:]) if Bc else fmpq_poly([])
        hit = None
        F = A * Bp
        if not F.is_zero():
            for t in samples(F):
                if Bp(t) > 0 and A(t) < 0: hit = t; break
        out['per'][X] = dict(r0=r0, r1=r1, W=W, thmD=bool(p0 * r0 < 0 and W > 0), fires=hit is not None, w=hit,
                             degen=F.is_zero())
    return out

def end_to_end(S, rx_mats, x, v, X, w, P, R):
    """explicit binder from Q2 at w; build extended network from reactions; check (l^2+w^2) | chi_ext, rest Routh-stable flag."""
    N, Y = rx_mats
    Pr, Pi = at_iw(P); Rr, Ri = at_iw(R)
    pr, pi, rr, ri = Pr(w), Pi(w), Rr(w), Ri(w)
    den = rr * rr + ri * ri; phr = (pr * rr + pi * ri) / den; phi = (pi * rr - pr * ri) / den
    assert phr < 0 and phi > 0
    beta = w * (-phr) / phi; alpha = phi * (beta ** 2 + w ** 2) / w
    i = S.index(X); xX = q(x[i]); kon = beta / (2 * xX); koff = beta - kon * xX; z = alpha / kon; xz = kon * xX * z / koff
    n, m = len(S), len(v)
    N2 = [list(r) + [0, 0] for r in N] + [[0] * (m + 2), [0] * (m + 2)]
    Y2 = [list(r) + [0, 0] for r in Y] + [[0] * (m + 2), [0] * (m + 2)]
    # reaction m: X + Z -> XZ ; m+1: XZ -> X + Z
    N2[i][m] -= 1; N2[n][m] -= 1; N2[n + 1][m] += 1; Y2[i][m] = 1; Y2[n][m] = 1
    N2[i][m + 1] += 1; N2[n][m + 1] += 1; N2[n + 1][m + 1] -= 1; Y2[n + 1][m + 1] = 1
    x2 = [q(e) for e in x] + [z, xz]; v2 = [q(e) for e in v] + [kon * xX * z, koff * xz]
    assert all(sum(N2[a][r] * v2[r] for r in range(m + 2)) == 0 for a in range(n + 2))
    chi = cpoly(jac(N2, Y2, v2, x2))
    zz, chir = strip_low(chi)
    quo, rem = divmod(chir, fmpq_poly([w * w, 0, 1]))
    return dict(div=rem.is_zero(), kon=kon, koff=koff, z=z, zeros=zz, rest=quo, alpha=alpha, beta=beta)

def n_rhp(P):
    """number of roots with Re > 0 (certified arb isolation); raises if a root ball meets the imaginary axis."""
    num = P.numer(); k = 0
    for r, mlt in num.complex_roots():
        if r.real > 0: k += mlt
        elif not (r.real < 0): raise RuntimeError('root ball meets imaginary axis')
    return k

def transversal_rest(P, R, alpha, beta, w):
    """reduced chi = (l+beta)P + alpha R. Returns (Re dl/dalpha at iw, rest Routh/arb-stable)."""
    lam = fmpq_poly([0, 1])
    chi = (lam + beta) * P + alpha * R   # reduced form of l^c[(l+b)p + a l r]
    quo, rem = divmod(chi, fmpq_poly([w * w, 0, 1])); assert rem.is_zero()
    # dl/dalpha = - R(l) / chi'(l) at l = i w ; evaluate exactly with Gaussian rationals
    def ev(p):
        re, im = at_iw(p); return re(w), im(w)
    nr, ni = ev(R); dr, di = ev(chi.derivative())
    # -(n/d) real part = -(nr*dr + ni*di)/(dr^2+di^2)
    re_dl = -(nr * dr + ni * di) / (dr * dr + di * di)
    return re_dl, n_rhp(quo) == 0
