"""check `stable-core-firing` exact decision WITHOUT h_X elimination and WITHOUT u = w^2:
P = reduced charpoly of core J, R = reduced charpoly of J with row/col X deleted (both from the Jacobian, own code).
fires <=> exists w > 0: Bp(w) := Im(P conj R)(iw)/w > 0 and A(w) := Re(P conj R)(iw) < 0.
Also an end-to-end check of every 'fires': alpha, beta from Q2 -> extended network from reactions -> (l^2+w^2) | chi_ext."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from checklib import *

def core_polys(net, X, x, v):
    sp, rx = NETS[net]; N, Y = stoich(sp, rx); n = len(sp)
    cl = n - rank(N)
    J = jac(N, Y, v, x)
    P = strip(charpoly(J), cl)
    R = strip(charpoly(minor(J, sp.index(X))), cl - 1)
    return P, R, J, cl

def AB(P, R):
    Pr, Pi = ipoly_at_iw(P); Rr, Ri = ipoly_at_iw(R)
    A = padd(pmul(Pr, Rr), pmul(Pi, Ri))
    B = padd(pmul(Pi, Rr), pscale(pmul(Pr, Ri), Fr(-1)))
    assert not B or B[0] == 0
    Bp = B[1:]
    return A, Bp

def count(S, lo, hi): return nvar(S, lo) - nvar(S, hi)

def samples(F):
    F = sqfree(F)
    if len(F) <= 1: return [Fr(1)]
    S = sturm(F); iv = [list(t) for t in pos_root_intervals(F)]
    B = cauchy(F)
    if not iv: return [Fr(1), B + 1]
    def refine_lo(k, floor):
        lo, hi = iv[k]
        while lo <= floor:
            mid = (lo + hi) / 2
            if count(S, mid, hi) == 1: lo = mid
            else: hi = mid
        iv[k] = [lo, hi]
    refine_lo(0, Fr(0)); out = [iv[0][0]]
    for k in range(len(iv) - 1):
        hk = iv[k][1]
        if peval(F, hk) != 0: out.append(hk)
        else:
            refine_lo(k + 1, hk); out.append(iv[k + 1][0])
    out.append(B + 1)
    for t in out: assert peval(F, t) != 0 and t > 0
    return out

def decide(net, X, x, v):
    P, R, J, cl = core_polys(net, X, x, v)
    A, Bp = AB(P, R)
    F = pmul(A, Bp)
    hit = None
    if F:
        for t in samples(F):
            if peval(Bp, t) > 0 and peval(A, t) < 0: hit = t; break
    # degenerate: common imaginary root of P and R (Phi undefined)
    Pr, Pi = ipoly_at_iw(P); Rr, Ri = ipoly_at_iw(R)
    g = pgcd(pgcd(Pr, Pi), pgcd(Rr, Ri))
    degen = len(g) > 1 and len(pos_root_intervals(g)) > 0
    return dict(fires=hit is not None, w=hit, stable=routh_stable(P), a6=P[-1], r0=R[-1], degen=degen, P=P, R=R)

def end_to_end(net, X, x, v, w):
    """from w with Phi(iw) in Q2: alpha, beta, explicit binder, check (l^2+w^2) | chi_ext exactly. Returns bool."""
    sp, rx = NETS[net]
    P, R, J, cl = core_polys(net, X, x, v)
    Pr, Pi = ipoly_at_iw(P); Rr, Ri = ipoly_at_iw(R)
    pr, pi, rr, ri = (peval(f, w) for f in (Pr, Pi, Rr, Ri))
    den = rr * rr + ri * ri
    phr, phi = (pr * rr + pi * ri) / den, (pi * rr - pr * ri) / den
    assert phr < 0 and phi > 0
    beta = w * (-phr) / phi; alpha = phi * (beta ** 2 + w ** 2) / w
    i = sp.index(X); xX = Fr(x[i])
    kon = beta / (2 * xX); koff = beta - kon * xX; z = alpha / kon; xz = kon * xX * z / koff
    sp2 = sp + ['Z', X + 'Z']; rx2 = rx + [X + '+Z>' + X + 'Z', X + 'Z>' + X + '+Z']
    N2, Y2 = stoich(sp2, rx2); x2 = list(x) + [z, xz]; v2 = list(v) + [kon * xX * z, koff * xz]
    assert all(sum(N2[a][r] * v2[r] for r in range(len(v2))) == 0 for a in range(len(sp2)))
    chi = charpoly(jac(N2, Y2, v2, x2))       # HIGH -> LOW
    lo = list(reversed(chi)); q, rem = pdivmod(lo, [w * w, Fr(0), Fr(1)])
    return not rem and koff > 0 and kon > 0 and z > 0
