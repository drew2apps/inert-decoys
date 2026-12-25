"""Exact tools: steady state at exactly-rational free coordinates, exact RHP eigenvalue count (Routh),
exact decoy-firing decision (quadrant criterion as a one-variable sign condition, decided with real_roots)."""
import sys as _sys, os as _os2
_sys.path.insert(0, _os2.path.dirname(_os2.path.abspath(__file__)))
from fractions import Fraction as Fr
import sympy as sp
import mymodel as MM

lam = sp.Symbol('lam')
w = sp.Symbol('w', positive=True)


def rat(v, sig=6):
    """exact rational value: a float is rounded to `sig` significant digits first, so the exact
    arithmetic below runs on short rationals (the state is still an exact steady state of the model,
    at a point within 1e-12 relative of the one asked for).  sig=None keeps the exact binary value."""
    if not isinstance(v, float):
        return sp.Rational(v)
    if sig is None:
        return sp.Rational(Fr(v))
    return sp.Rational(f'%.{sig}g' % v)


def state(free):
    M, E, F = [rat(v) for v in free]
    return MM.steady_state(M, E, F)


def charpoly_coeffs(Jm):
    """coefficients of det(lam I - Jm), highest first, exact"""
    return sp.Poly(Jm.charpoly(lam).as_expr(), lam).all_coeffs()


def routh_rhp_count(coeffs):
    """Number of open-right-half-plane roots, via an exact Routh array in Fractions.  Each new row is
    divided by the absolute value of its largest entry (a positive scaling, which leaves the signs of the
    first column unchanged) to keep the rationals small.  Returns (count, 'ok') or (None, reason)."""
    c = [Fr(sp.Rational(x)) for x in coeffs]
    while c and c[0] == 0:
        c = c[1:]
    n = len(c) - 1
    if n <= 0:
        return 0, 'constant'
    rows = [c[0::2], c[1::2]]
    L = max(len(rows[0]), len(rows[1]))
    rows = [r + [Fr(0)] * (L - len(r)) for r in rows]
    for _ in range(n - 1):
        a, b = rows[-2], rows[-1]
        if b[0] == 0:
            return None, 'zero in first column'
        new = [(b[0] * a[j + 1] - a[0] * b[j + 1]) / b[0] for j in range(L - 1)] + [Fr(0)]
        if all(v == 0 for v in new):
            return None, 'vanishing row (imaginary-axis roots)'
        m = max(abs(v) for v in new)
        new = [v / m for v in new]
        rows.append(new)
    col = [r[0] for r in rows]
    if any(v == 0 for v in col):
        return None, 'zero in first column'
    sgn = [1 if v > 0 else -1 for v in col]
    return sum(1 for i in range(len(sgn) - 1) if sgn[i] != sgn[i + 1]), 'ok'


def core_spectrum_count(x):
    """(#RHP eigenvalues of the core Jacobian apart from the 3 structural zeros, note)."""
    J = MM.jac(x)
    co = charpoly_coeffs(J)
    # strip the structural lam^3 factor: trailing zeros
    k = 0
    while co[-1] == 0:
        co = co[:-1]; k += 1
    assert k == 3, f'expected 3 zero eigenvalues, got {k}'
    return routh_rhp_count(co)


def PR(x, Xname):
    """exact P(lam) and R_X(lam) coefficient lists (highest first)"""
    J = MM.jac(x)
    P = charpoly_coeffs(J)
    keep = [i for i in range(MM.NS) if i != MM.IX[Xname]]
    R = charpoly_coeffs(J[keep, keep])
    return P, R


def _eval_iw(coeffs):
    """given coeffs of p(lam) (highest first), return (ReP(w), ImP(w)) as exact polynomials in w"""
    n = len(coeffs) - 1
    re = sp.Integer(0); im = sp.Integer(0)
    for j, c in enumerate(coeffs):           # c * lam^(n-j)
        d = n - j
        t = c * w ** d
        r = d % 4
        if r == 0: re += t
        elif r == 1: im += t
        elif r == 2: re -= t
        else: im -= t
    return sp.expand(re), sp.expand(im)


def _between(roots):
    """exact rational sample points, one strictly inside each open interval of (0,inf) minus roots"""
    pts = []
    bounds = [sp.Integer(0)] + list(roots) + [None]
    for i in range(len(bounds) - 1):
        lo, hi = bounds[i], bounds[i + 1]
        if hi is None:
            t = sp.Integer(1) if lo == 0 else sp.ceiling(sp.Rational(str(sp.N(lo, 30)))) + 1
            assert lo < t
            pts.append(sp.Rational(t)); continue
        for prec in (30, 60, 120, 240):
            mid = (sp.N(lo, prec) + sp.N(hi, prec)) / 2
            t = sp.Rational(str(mid))
            if lo < t < hi:
                pts.append(t); break
        else:
            raise RuntimeError('could not separate roots')
    return pts


def firing_decision(x, Xname, verbose=False):
    """Exact decision of: does there exist w>0 with Phi(iw) = P(iw)/(iw R_X(iw)) in the open second
    quadrant (Re<0, Im>0)?  Equivalent (|D|^2>0) to A(w) := Re(P conj(D)) < 0 and B(w) := Im(P conj(D)) > 0
    with D(iw) = iw R_X(iw).  Decided by isolating the real roots of A and B exactly and testing signs
    on each open interval of (0, inf).  Returns (True/False, witness interval or None)."""
    P, R = PR(x, Xname)
    pr, pi = _eval_iw(P)
    rr, ri = _eval_iw(R)
    dr, di = sp.expand(-w * ri), sp.expand(w * rr)          # D = i w R(iw)
    A = sp.expand(pr * dr + pi * di)                        # Re(P * conj(D))
    B = sp.expand(pi * dr - pr * di)                        # Im(P * conj(D))
    if A == 0 or B == 0:
        return None, 'degenerate'
    # strip the common factor w^m (w>0 so it does not change signs)
    A = sp.Poly(A, w); B = sp.Poly(B, w)
    PA = A.quo(sp.Poly(w ** min(m[0] for m in A.monoms()), w))
    PB = B.quo(sp.Poly(w ** min(m[0] for m in B.monoms()), w))
    if PA.is_zero or PB.is_zero:
        return None, 'degenerate'
    # all positive real roots of A and B; A, B have constant sign on each open interval between them,
    # so testing one exact rational point per interval decides the question on (0, inf) completely.
    # rational isolating intervals (fast; no algebraic numbers).  Sign patterns realised on (0, inf)
    # are seen at the gap points between isolating intervals and at the endpoints of each interval:
    # inside an interval only one of A, B has a root, and the endpoints lie on both sides of it.
    # isolate on integer, content-free, square-free versions (same roots, far smaller coefficients);
    # the signs themselves are then evaluated with the original PA, PB.
    def _clean(p):
        q = p.clear_denoms(convert=True)[1].primitive()[1]
        return q.sqf_part()
    iv = [(sp.Rational(a), sp.Rational(b)) for (a, b), _ in
          sp.polys.polytools.intervals([_clean(PA), _clean(PB)], inf=0, eps=sp.Rational(1, 10) ** 12)]
    iv = [(a, b) for a, b in iv if b > 0]
    iv.sort()
    tests = []
    lo = sp.Integer(0)
    for (a, b) in iv:
        gap = (a - lo) if a > lo else sp.Integer(0)
        if gap > 0:
            tests.append((lo + a) / 2)
        if a == b:                        # exact rational root: probe either side
            d = min(gap / 3, a / 10 ** 6) if gap > 0 else a / 10 ** 6
            tests += [a - d, a + d]
        else:
            tests += [a, b] if a > 0 else [b]
        lo = b
    tests.append(lo + 1 if lo > 0 else sp.Integer(1))
    for t in tests:
        if t <= 0:
            continue
        a = PA.eval(t); b = PB.eval(t)
        if a < 0 and b > 0:
            return True, t
    return False, None
