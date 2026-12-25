"""Theorem C (end complexes): for X = M_0E (and by mirror symmetry M_nF), at every positive steady state of the
n-site cycle (irreversible binding), r0 >= 0 implies p0 > 0. Hence r0 < 0 at every saddle, for every n >= 1.

Aggregated form (Theorem A): with S_M = sum x_{M_a}, mu = sum a x_{M_a}, S_C = sum x_{C_b}, beta = sum b x_{C_b},
S_D = sum x_{D_c}, delta = sum (c-1) x_{D_c}:
  P = E F (S_M+S_C+S_D) + E (mu S_D - S_M delta) + F (S_M (beta+S_C) - mu S_C) + (S_M+E+F)(beta S_D - S_C delta),
and p0 = (prod phi^3)(prod h) P, r0 = (prod phi^3)(prod h) x_X dP/dx_X.
Certificate: with x0 = x_{M_0E}, S_C = x0 + S', P = x0 G + H, and
  (S_M+E+F) H = ((S_M+E+F) S' + E S_M) G + R,
R a polynomial with nonnegative coefficients in the nonnegative quantities (E,F,S_M,mu,S_D,delta,S',beta) and a
positive monomial E F^2 S_D that is never zero.
Checks: (1) aggregated P equals the closed form of Theorem A for n <= 9; (2) the identity and sign of R
(symbolic); (3) the identity in the full species variables for n <= 6 (expanded, exact)."""
import sympy as sp, itertools, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nsite_closed_form import cT, species

E, F, SM, mu, SD, de, Sp, be, x0 = sp.symbols('E F S_M mu S_D delta Sp beta x0', nonnegative=True)
def Pagg(E, F, SM, mu, SC, be, SD, de):
    return E*F*(SM+SC+SD) + E*(mu*SD - SM*de) + F*(SM*(be+SC) - mu*SC) + (SM+E+F)*(be*SD - SC*de)
P = sp.expand(Pagg(E, F, SM, mu, x0+Sp, be, SD, de))
G = sp.expand(sp.diff(P, x0)); H = sp.expand(P.subs(x0, 0))
assert sp.expand(P - x0*G - H) == 0
lam = (SM+E+F)*Sp + E*SM
R = sp.expand((SM+E+F)*H - lam*G)
Rp = sp.Poly(R, E, F, SM, mu, SD, de, Sp, be)
coeffs = dict(zip([str(m) for m in Rp.monoms()], [int(c) for c in Rp.coeffs()]))
out = {'G': str(G), 'R_terms': len(coeffs), 'R_negative_terms': sum(1 for c in coeffs.values() if c < 0),
       'R': str(R)}
print('G =', G); print('R =', sp.factor(R)); print('R terms', len(coeffs), 'negative', out['R_negative_terms'])
assert out['R_negative_terms'] == 0
# (1) aggregated vs closed form
agg_ok = {}
for n in range(1, 10):
    sps = species(n); xs = {s: sp.Symbol('x_'+s) for s in sps}
    Pc = sum(v*xs[a]*xs[b]*xs[c] for (T, v) in cT(n).items() for (a, b, c) in [tuple(T)])
    SMn = sum(xs[f'M{a}'] for a in range(n+1)); mun = sum(a*xs[f'M{a}'] for a in range(n+1))
    SCn = sum(xs[f'M{b}E'] for b in range(n)); ben = sum(b*xs[f'M{b}E'] for b in range(n))
    SDn = sum(xs[f'M{c}F'] for c in range(1, n+1)); den = sum((c-1)*xs[f'M{c}F'] for c in range(1, n+1))
    agg_ok[n] = sp.expand(Pc - Pagg(xs['E'], xs['F'], SMn, mun, SCn, ben, SDn, den)) == 0
    # (3) identity in full variables
    if n <= 6:
        X = xs['M0E']; Pn = sp.expand(Pc); Gn = sp.diff(Pn, X); Hn = Pn.subs(X, 0)
        Spn = SCn - X
        Rn = sp.expand((SMn+xs['E']+xs['F'])*Hn - ((SMn+xs['E']+xs['F'])*Spn + xs['E']*SMn)*Gn)
        negs = [c for c in sp.Poly(Rn, *xs.values()).coeffs() if c < 0] if Rn != 0 else []
        agg_ok[f'full_identity_n{n}_R_negative_coeffs'] = len(negs)
        # mirror: X = M_nF
        Xm = xs[f'M{n}F']; Gm = sp.diff(Pn, Xm); Hm = Pn.subs(Xm, 0)
        SDm = SDn - Xm
        Rm = sp.expand((SMn+xs['E']+xs['F'])*Hm - ((SMn+xs['E']+xs['F'])*SDm + xs['F']*SMn)*Gm)
        agg_ok[f'mirror_MnF_n{n}_R_negative_coeffs'] = len([c for c in sp.Poly(Rm, *xs.values()).coeffs() if c < 0])
    print(n, agg_ok, flush=True)
out['checks'] = {str(k): v for k, v in agg_ok.items()}
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'end_complex_cert.json'), 'w'), indent=1)
