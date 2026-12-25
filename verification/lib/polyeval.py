"""Plain-Python evaluation of polynomials given as (monomial list, coefficient list) or dicts, modulo p or exactly."""
from fractions import Fraction as Fr


def eval_mod(monoms, coeffs, xs, p):
    xs = [x % p for x in xs]
    nv = len(xs)
    md = [max((m[i] for m in monoms), default=0) for i in range(nv)]
    pw = [[pow(xs[i], e, p) for e in range(md[i] + 1)] for i in range(nv)]
    acc = 0
    for m, c in zip(monoms, coeffs):
        t = int(c) % p
        for i in range(nv):
            e = m[i]
            if e:
                t = t * pw[i][e] % p
        acc += t
    return acc % p


def eval_flint_mod(poly, xs, p):
    return eval_mod(poly.monoms(), [int(c) for c in poly.coeffs()], xs, p)


def eval_exact(d, xs):
    s = Fr(0)
    for e, c in d.items():
        t = Fr(int(c))
        for x, k in zip(xs, e):
            if k:
                t *= Fr(x) ** int(k)
        s += t
    return s


PRIMES = [2305843009213693951, 2305843009213693921, 4611686018427387847]   # 2^61-1 and two more primes (checked)


def eval_flint_points_mod(poly, pts_p, chunk=200000, adjust=None):
    """Evaluate a (possibly huge) flint polynomial at several points modulo primes without materialising all
    monomials at once.  pts_p: list of (xs, p).  adjust: optional {term index: added integer} (planted controls).
    Coefficients and exponents are read one term at a time; the arithmetic is plain Python."""
    n = len(poly)
    degs = [int(d) for d in poly.degrees()] if n else []
    tables = [([[pow(x % p, e, p) for e in range(dg + 1)] for x, dg in zip(xs, degs)], p) for xs, p in pts_p]
    acc = [0] * len(pts_p)
    adjust = adjust or {}
    for start in range(0, n, chunk):
        stop = min(n, start + chunk)
        ms = [poly.monomial(i) for i in range(start, stop)]
        cs = [int(poly.coefficient(i)) + adjust.get(i, 0) for i in range(start, stop)]
        for k, (pw, p) in enumerate(tables):
            a = 0
            for m, c in zip(ms, cs):
                t = c
                for i, e in enumerate(m):
                    if e:
                        t = t * pw[i][e] % p
                a += t
            acc[k] = (acc[k] + a) % p
        del ms, cs
    return acc
