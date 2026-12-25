"""Bogdanov-Takens and first Lyapunov coefficients for decoy systems (study `sign-lemmas-and-witnesses`). Exact (sympy rationals) for BT.
Reduced coordinates on the stoichiometric class: x = x0 + P y, P = basis of im N, Pplus = (P^T P)^-1 P^T."""
import json, sys, os
import sympy as sp
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))

def build(species, reactions, k, x):
    X = sp.symbols(' '.join('x_' + s for s in species))
    ix = {s: i for i, s in enumerate(species)}
    n, nr = len(species), len(reactions)
    N = sp.zeros(n, nr); rates = []
    for j, (a, b) in enumerate(reactions):
        r = sp.Rational(k[j])
        for s in a.split('+'): N[ix[s], j] -= 1; r *= X[ix[s]]
        for s in b.split('+'): N[ix[s], j] += 1
        rates.append(r)
    f = N * sp.Matrix(rates)
    x0 = sp.Matrix([sp.Rational(e) for e in x])
    sub = dict(zip(X, x0))
    assert all(sp.simplify(e.subs(sub)) == 0 for e in f), 'not a steady state'
    J = f.jacobian(X).subs(sub)
    H = [sp.hessian(fi, X).subs(sub) for fi in f]          # constant (quadratic system)
    # basis of the stoichiometric subspace
    cols = []
    M = sp.zeros(n, 0)
    for j in range(nr):
        M2 = M.row_join(N[:, j])
        if M2.rank() > M.rank(): M = M2
    P = M
    Pp = (P.T * P).inv() * P.T
    return dict(N=N, J=J, H=H, P=P, Pp=Pp, n=n)

def Bfull(H, u, v):
    return sp.Matrix([(u.T * Hi * v)[0, 0] for Hi in H])

def bt(d):
    P, Pp, J, H = d['P'], d['Pp'], d['J'], d['H']
    A = Pp * J * P
    m = A.shape[0]
    cp = A.charpoly(sp.Symbol('l')).all_coeffs()[::-1]
    assert cp[0] == 0 and cp[1] == 0 and cp[2] != 0, ('not a double zero', cp[:3])
    q0 = A.nullspace(); assert len(q0) == 1; q0 = q0[0]
    q1 = (A.row_join(q0)).rref()  # solve A q1 = q0 (least)
    q1 = A.gauss_jordan_solve(q0)[0].subs({s: 0 for s in A.gauss_jordan_solve(q0)[1]})
    p1 = A.T.nullspace(); assert len(p1) == 1; p1 = p1[0]
    sol, par = A.T.gauss_jordan_solve(p1); p0 = sol.subs({s: 0 for s in par})
    c = (q0.T * p0)[0, 0]; p0 = p0 / c; p1 = p1 / c
    q1 = q1 - (q1.T * p0)[0, 0] * q0
    assert (q1.T * p1)[0, 0] == 1 and (q0.T * p1)[0, 0] == 0 and (q1.T * p0)[0, 0] == 0
    Br = lambda u, v: Pp * Bfull(H, P * u, P * v)
    a = sp.Rational(1, 2) * (p1.T * Br(q0, q0))[0, 0]
    b = (p0.T * Br(q0, q0))[0, 0] + (p1.T * Br(q0, q1))[0, 0]
    others = sp.Poly(sum(cp[i] * sp.Symbol('l') ** (i - 2) for i in range(2, len(cp))), sp.Symbol('l'))
    return a, b, others

if __name__ == '__main__':
    e = json.load(open(sys.argv[1]))
    d = build(e['species'], e['reactions'], e['k'], e['x'])
    a, b, oth = bt(d)
    print('a =', a, float(a)); print('b =', b, float(b)); print('sign(ab) =', sp.sign(a * b))
    print('other factor roots:', [complex(r) for r in sp.Poly(oth).nroots()])
