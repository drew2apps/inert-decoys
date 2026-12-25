"""Exact firing decision (quadrant criterion, Proposition quadrant of the paper) for reduced polynomials p, r.
X fires iff for some u = omega^2 > 0: Re(p conj r)(i omega) < 0 < Im(p conj r)(i omega)/omega.
Re and Im/omega are polynomials in u with rational coefficients. The positive real roots of the squarefree part of
their product are isolated rigorously (flint/arb complex_roots: isolating balls, real roots returned with zero
imaginary part); the sign pattern is constant between consecutive roots and is tested exactly at a rational point of
each gap."""
import flint
from fractions import Fraction as Fr

def _parts(c):
    re, im = {}, {}
    for k, a in enumerate(c):
        j, e = k % 4, k//2
        if j == 0: re[e] = re.get(e, 0) + a
        elif j == 2: re[e] = re.get(e, 0) - a
        elif j == 1: im[e] = im.get(e, 0) + a
        else: im[e] = im.get(e, 0) - a
    return re, im

def _qpoly(d):
    if not d: return flint.fmpq_poly([0])
    deg = max(d); return flint.fmpq_poly([flint.fmpq(Fr(d.get(i, 0)).numerator, Fr(d.get(i, 0)).denominator) for i in range(deg+1)])

def re_im(p, r):
    pr, pi = _parts(p); rr, ri = _parts(r)
    Pre, Pim, Rre, Rim = map(_qpoly, (pr, pi, rr, ri))
    u = flint.fmpq_poly([0, 1])
    return Pre*Rre + u*Pim*Rim, Pim*Rre - Pre*Rim

def _ev(P, t):
    return P(flint.fmpq(t.numerator, t.denominator))

def fires(p, r):
    Re, Im = re_im(p, r)
    prod = Re*Im
    if prod == 0:
        return None, None
    num = prod.numer()            # fmpz_poly
    sq = flint.fmpz_poly(1)
    for f, e in num.factor_squarefree()[1]: sq *= f
    roots = []
    for z in sq.complex_roots():
        z = z[0] if isinstance(z, tuple) else z
        if z.imag == 0 and z.real > 0:
            roots.append(z.real)
    # rational separators
    mids = []
    rs = sorted(roots, key=lambda b: float(b.mid()))
    for b in rs:
        lo = Fr(str(b.lower().mid().str(30, radius=False))) if False else None
    bounds = []
    for b in rs:
        a = b.mid(); rad = b.rad()
        lo = Fr(a.str(40, radius=False)) - Fr((rad*2).str(40, radius=False)) - Fr(1, 10**35)
        hi = Fr(a.str(40, radius=False)) + Fr((rad*2).str(40, radius=False)) + Fr(1, 10**35)
        bounds.append((lo, hi))
    for i in range(len(bounds)-1):
        assert bounds[i][1] < bounds[i+1][0], 'root balls not separated'
    tests = []
    edges = [Fr(0)] + [x for b in bounds for x in b]
    if bounds and bounds[0][0] <= 0:
        # fix: the first root ball reaches 0, so (0, first root) had no test point.
        # Find exactly (Sturm counts) a rational c > 0 with no root of the squarefree product in [0, c].
        import sympy as _S
        _u = _S.Symbol('u')
        _Q = _S.Poly([int(sq[i]) for i in range(sq.degree(), -1, -1)], _u)
        c = Fr(bounds[0][1]) if bounds[0][1] > 0 else Fr(1)
        while _Q.count_roots(0, _S.Rational(c.numerator, c.denominator)) > 0: c /= 2
        tests.append(c)
        bounds[0] = (c, bounds[0][1])
    else:
        tests.append(bounds[0][0]/2 if bounds else Fr(1))
    for i in range(len(bounds)-1): tests.append((bounds[i][1] + bounds[i+1][0])/2)
    if bounds: tests.append(bounds[-1][1]*2 + 1)
    for t in tests:
        if t > 0 and _ev(Re, t) < 0 and _ev(Im, t) > 0:
            return True, t
    return False, None
