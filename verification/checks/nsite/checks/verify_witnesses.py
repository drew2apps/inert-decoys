"""Independent re-check of the stored firing-survey witnesses (n = 3, 4, 5): rate constants k = phi/x^y, ODE right-hand
side written out and differentiated by sympy (not the K diag(h) builder), steady state checked exactly, reduced
characteristic polynomials p (core) and r (column X zeroed) recomputed, then:
  'nofire' : exact quadrant decision (firing.fires) is False and r0 > 0 > p0;
  'hopf'   : index-one saddle, W > 0, and at (alpha0, beta0) = (p0^2/W, -p0 r0/W) the extended polynomial
             G = (lam+beta0) p + alpha0 r has a double zero and its other roots in the open left half-plane (exact Routh)."""
import json, sys, os
from fractions import Fraction as Fr
import sympy as S
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nsite_closed_form import species
from nsite_tools import reactions, nR_exact
from firing import fires

def reduced_sympy(n, phi, x, clamp=None):
    sp = species(n); xs = S.symbols('y0:%d' % len(sp)); ix = {s: i for i, s in enumerate(sp)}
    f = [0]*len(sp)
    for a, b, k in reactions(n):
        mono = S.Mul(*[S.Rational(x[s])**c for s, c in a.items()])
        rate = S.Rational(phi[k])/mono*S.Mul(*[xs[ix[s]]**c for s, c in a.items()])
        for s, c in a.items(): f[ix[s]] -= c*rate
        for s, c in b.items(): f[ix[s]] += c*rate
    sub = {xs[i]: S.Rational(x[s]) for i, s in enumerate(sp)}
    assert all(S.simplify(fi.subs(sub)) == 0 for fi in f)
    J = S.Matrix([[S.diff(fi, xx).subs(sub) for xx in xs] for fi in f])
    if clamp is not None: J[:, ix[clamp]] = S.zeros(len(sp), 1)
    lam = S.Symbol('lam'); co = S.Poly(J.charpoly(lam).as_expr(), lam).all_coeffs()[::-1]
    assert all(c == 0 for c in co[:3])
    return [Fr(int(S.Rational(c).p), int(S.Rational(c).q)) for c in co[3:]]

def pmul(a, b):
    out = [Fr(0)]*(len(a)+len(b)-1)
    for i, u in enumerate(a):
        for j, v in enumerate(b): out[i+j] += u*v
    return out

if __name__ == '__main__':
    d = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), sys.argv[1])))
    rep = {}
    for n, v in d.items():
        n = int(n)
        for key, w in v['witnesses'].items():
            X, kind = key.split()
            phi = [Fr(a) for a in w['phi']]; x = {s: Fr(a) for s, a in w['x'].items()}
            p = reduced_sympy(n, phi, x); r = reduced_sympy(n, phi, x, clamp=X)
            assert p[0] < 0 < r[0]
            if kind == 'nofire':
                ok = fires(p, r)[0] is False
            else:
                W = p[1]*r[0] - p[0]*r[1]; a0 = p[0]**2/W; b0 = -p[0]*r[0]/W
                G = pmul([b0, Fr(1)], p); G = [g + (a0*r[i] if i < len(r) else 0) for i, g in enumerate(G)]
                ok = (nR_exact(p) == 1 and W > 0 and G[0] == 0 and G[1] == 0 and G[2] != 0
                      and nR_exact([c/G[-1] for c in G[2:]]) == 0 and str(a0) == w['alpha0'])
            rep[f'n={n} {key}'] = ok
            print(n, key, ok, flush=True)
    assert all(rep.values())
    json.dump(rep, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'verify_witnesses.json'), 'w'), indent=1)
