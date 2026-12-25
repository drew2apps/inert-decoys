"""Independent exact tools. Polynomials as lists of Fractions/ints, highest degree first, monic."""
import sympy as sp
from fractions import Fraction as Fr
u, lam, w = sp.symbols('u lam w')

def RI(p, r):
    """Return (R(u), I(u)) with p(iw) conj r(iw) = R(w^2) + i w I(w^2), as sympy Polys in u (exact)."""
    P = sp.Poly(list(map(sp.Rational, p)), lam)
    Rr = sp.Poly(list(map(sp.Rational, r)), lam)
    # p(iw) = pe(u) + i w po(u) where pe, po from even/odd parts
    def split(Q):
        c = Q.all_coeffs()[::-1]  # low first
        ev = sum(c[k] * (-u) ** (k // 2) for k in range(0, len(c), 2))
        od = sum(c[k] * (-u) ** ((k - 1) // 2) for k in range(1, len(c), 2))
        return sp.expand(ev), sp.expand(od)
    pe, po = split(P); re_, ro = split(Rr)
    # (pe + i w po)(re - i w ro) = pe re + u po ro + i w (po re - pe ro)
    R = sp.Poly(sp.expand(pe * re_ + u * po * ro), u)
    I = sp.Poly(sp.expand(po * re_ - pe * ro), u)
    return R, I

def sample_points(polys):
    """Rational points in (0,inf) meeting every open sign-cell of the given polys on u>0 (between consecutive
    distinct positive roots, and beyond the last)."""
    prod = sp.Integer(1)
    for Q in polys:
        if not Q.is_zero and Q.degree() > 0:
            prod *= Q.as_expr()
    if prod == 1:
        return [sp.Integer(1)]
    Pq = sp.Poly(prod, u).sqf_part()
    ivs = [iv for iv, m in Pq.intervals(eps=sp.Rational(1, 10**12))]
    roots = sorted([(sp.Rational(a), sp.Rational(b)) for a, b in ivs], key=lambda x: x[0])
    pos = [(a, b) for a, b in roots if b > 0]
    pts = []
    left = sp.Integer(0)
    for a, b in pos:
        lo = max(left, sp.Integer(0))
        hi = a
        if hi > lo:
            pts.append((lo + hi) / 2)
        left = b
    pts.append(left + 1)
    # safety: drop any point that is a root
    pts = [t for t in pts if t > 0 and all(Q.is_zero or Q.eval(t) != 0 for Q in polys)]
    return pts

def fires_exact(p, r):
    R, I = RI(p, r)
    for t in sample_points([R, I]):
        if R.eval(t) < 0 and I.eval(t) > 0:
            return True
    return False

def nR(q):
    """Number of roots with positive real part of real poly q (exact via sympy count_roots on complex rectangle is
    slow); use Routh array with exact rationals; falls back to sympy nroots if a zero pivot appears."""
    c = [sp.Rational(x) for x in q]
    n = len(c) - 1
    rows = [c[0::2], c[1::2]]
    L = len(rows[0])
    rows[1] = rows[1] + [0] * (L - len(rows[1]))
    for k in range(2, n + 1):
        a, b = rows[-2], rows[-1]
        if b[0] == 0:
            rts = sp.Poly(c, lam).nroots(n=50)
            return sum(1 for z in rts if sp.re(z) > 0)
        nr = [(b[0] * a[j + 1] - a[0] * b[j + 1]) / b[0] for j in range(L - 1)] + [0]
        rows.append(nr)
    first = [rw[0] for rw in rows[:n + 1]]
    return sum(1 for i in range(len(first) - 1) if (first[i] > 0) != (first[i + 1] > 0))
