"""LP certificate search (exact check afterwards): find monomial-combination multipliers m >= 0 (nonzero), A >= 0 with
m*Q + A*P all coefficients >= 0, where P = p0/(c0 c1)^3 and Q = g0/(c0^3 c1^3 * prefactor) for M+E (and Mpp+F).
Then p0 < 0 implies Q >= 0, hence g0 >= 0, G0 <= 0 and r(0) = p0/D* - g0 < 0 for every D* > 0.
computed (exact check of the identity's coefficient signs with sympy rationals)."""
import itertools, sympy as sp, numpy as np
from scipy.optimize import linprog
h = sp.symbols('h0:9', positive=True)
h0,h1,h2,h3,h4,h5,h6,h7,h8 = h
P = (h0*h1*h2*h3*h5*h7 - h0*h1*h2*h3*h6*h8 + h0*h1*h2*h4*h5*h7 - h0*h1*h2*h4*h6*h8 + h0*h1*h2*h5*h6*h7 + h0*h1*h2*h5*h6*h8 + h0*h1*h2*h5*h7*h8 + h0*h1*h2*h6*h7*h8 + h0*h1*h3*h4*h5*h7 - h0*h1*h3*h4*h6*h8 - h0*h1*h3*h6*h7*h8 + 2*h0*h1*h4*h5*h6*h7 + h0*h1*h4*h5*h6*h8 + h0*h1*h5*h6*h7*h8 + h0*h2*h3*h4*h5*h7 - h0*h2*h3*h4*h6*h8 + h0*h2*h3*h5*h7*h8 + h0*h2*h4*h5*h6*h7 + h0*h2*h5*h6*h7*h8 + h1*h2*h3*h4*h5*h7 - h1*h2*h3*h4*h6*h8 + 2*h1*h2*h3*h5*h7*h8 + h1*h2*h3*h6*h7*h8 - h1*h2*h4*h5*h6*h8 + h1*h2*h5*h6*h7*h8)
QS = {'M+E': h0*h1*h2*h3 + h0*h1*h2*h4 - h0*h1*h2*h7 + h0*h1*h3*h4 + h0*h1*h3*h7 + h0*h2*h3*h4 + h1*h2*h3*h4 - h1*h2*h3*h7,
      'Mpp+F': h0*h1*h2*h3 + h0*h1*h2*h4 - h0*h1*h2*h5 + h0*h1*h3*h4 - h0*h1*h4*h5 + h0*h2*h3*h4 + h1*h2*h3*h4 + h1*h2*h4*h5}
def mons(deg):
    return [sp.Mul(*[h[i] for i in comb]) for comb in itertools.combinations_with_replacement(range(9), deg)]
for name, Q in QS.items():
    for dA in (0, 1):
        mA = mons(dA); mM = mons(dA + 2)
        terms = [sp.Poly(sp.expand(a * P), *h) for a in mA] + [sp.Poly(sp.expand(m * Q), *h) for m in mM]
        keys = sorted({mo for t in terms for mo in t.as_dict()})
        kidx = {k: i for i, k in enumerate(keys)}
        Amat = np.zeros((len(keys), len(terms)))
        for jj, t in enumerate(terms):
            for mo, co in t.as_dict().items():
                Amat[kidx[mo], jj] = float(co)
        nA = len(mA)
        # constraints: -Amat x <= 0 ; sum of m-coeffs = 1 ; x >= 0
        Aeq = np.zeros((1, len(terms))); Aeq[0, nA:] = 1
        res = linprog(np.zeros(len(terms)), A_ub=-Amat, b_ub=np.zeros(len(keys)), A_eq=Aeq, b_eq=[1], bounds=(0, None), method='highs')
        print(name, 'deg A', dA, 'LP status', res.status, res.message[:40])
        if res.status == 0:
            x = res.x
            # rationalise and exact check
            xr = [sp.nsimplify(round(xi, 9), rational=True) if xi > 1e-9 else 0 for xi in x]
            cert = sp.expand(sum(xr[k] * mA[k] for k in range(nA)) * P + sum(xr[nA + k] * mM[k] for k in range(len(mM))) * Q)
            cs = sp.Poly(cert, *h).coeffs()
            print('   exact: min coeff', min(cs), 'n terms', len(cs))
            print('   A =', sum(xr[k] * mA[k] for k in range(nA)))
            print('   m =', sum(xr[nA + k] * mM[k] for k in range(len(mM))))
            break
