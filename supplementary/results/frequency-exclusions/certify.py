"""Exact certification (flint, integer arithmetic) of an LP certificate from lp_eq.py:
 sigma * T - mu * a6 = P with sigma >= 0 coefficientwise, sigma != 0, P >= 0 coefficientwise, P != 0.
On the positive orthant with a6 = 0 this gives sigma*T = P > 0, so T > 0.
Writes cert_<net>_<X>_<target>.json (exponent-tuple -> rational, for sigma and mu) for the independent sympy check."""
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import os, sys, json, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import flint
import plib


def target_poly(net, X, target):
    S, a, b, d, m, i = plib.bd(net, X); hX = S['H'][i]
    if target == 'G':
        return S, a[m - 1] ** 2 + hX * (a[m - 2] * d[m] - a[m - 1] * d[m - 1]), a[m]
    if target == 'a5':
        return S, a[m - 1], a[m]
    if target == 'b5':
        return S, b[m - 1], b[m]
    if target == 'd5':
        return S, d[m - 1], d[m]
    if target == 'Lam':
        return S, b[m - 1] * d[m - 1] - b[m] * d[m - 2], d[m]
    raise SystemExit('target?')


def frompairs(ctx, pairs, den):
    return ctx.from_dict({tuple(e): int(Fr(v) * den) for e, v in pairs})


def check(net, X, target, sig, mu):
    """sig, mu: lists of (exponent tuple, Fraction).  Returns (ok, nterms P, negatives)."""
    S, T, a6 = target_poly(net, X, target); ctx = S['ctx']
    den = 1
    for _, v in sig + mu:
        den = den * Fr(v).denominator // flint.fmpz(den).gcd(Fr(v).denominator) if False else den
    import math
    for _, v in sig + mu: den = den * Fr(v).denominator // math.gcd(den, Fr(v).denominator)
    s = frompairs(ctx, sig, den); u = frompairs(ctx, mu, den)
    P = s * T - u * a6
    neg = sum(1 for c in P.coeffs() if c < 0)
    ok = neg == 0 and P != 0 and s != 0 and all(c > 0 for c in s.coeffs())
    return ok, len(P), neg


if __name__ == '__main__':
    fn = sys.argv[1]; maxden = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
    D = pickle.load(open(fn, 'rb')); x = D['x']; ns = D['ns']
    sig = [(e, Fr(float(v)).limit_denominator(maxden)) for e, v in zip(D['Ms'], x[:ns]) if v > 1e-9]
    mu = [(e, Fr(float(v)).limit_denominator(maxden)) for e, v in zip(D['Mm'], x[ns:-1]) if abs(v) > 1e-9]
    sig = [(e, v) for e, v in sig if v != 0]; mu = [(e, v) for e, v in mu if v != 0]
    ok, nP, neg = check(D['net'], D['X'], D['target'], sig, mu)
    print(fn, 'sigma terms', len(sig), 'mu terms', len(mu), 'P terms', nP, 'negative', neg, 'OK' if ok else 'FAIL')
    if ok:
        json.dump(dict(net=D['net'], X=D['X'], target=D['target'],
                       sigma=[[list(e), str(v)] for e, v in sig], mu=[[list(e), str(v)] for e, v in mu]),
                  open(f"cert_{D['net']}_{D['X']}_{D['target']}.json", 'w'))
