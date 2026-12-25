"""Second, independent computation of the BT coefficients at the double-zero example (study `sign-lemmas-and-witnesses`):
different basis of the stoichiometric subspace (orthogonal complement of the conservation laws, built from the
left kernel), and numerical second derivatives of the vector field by exact central differences (quadratic field:
exact), with q0 scaled to unit first nonzero entry in the full space. b and sign(ab) are basis-invariant."""
import json, sys, os
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bt import build
e = json.load(open(sys.argv[1]))
d = build(e['species'], e['reactions'], e['k'], e['x'])
N, J = d['N'], d['J']
n = N.shape[0]
L = N.T.nullspace()                       # conservation laws (vectors z with z^T N = 0)
Zm = sp.Matrix.hstack(*L).T              # c x n
P = sp.Matrix.hstack(*Zm.nullspace())    # basis of {u : Z u = 0} = stoichiometric subspace
Pp = (P.T * P).inv() * P.T
X = sp.symbols(' '.join('x_' + s for s in e['species']))
ix = {s: i for i, s in enumerate(e['species'])}
rates = []; Nn = sp.zeros(n, len(e['reactions']))
for j, (a, b) in enumerate(e['reactions']):
    r = sp.Rational(e['k'][j])
    for s in a.split('+'): Nn[ix[s], j] -= 1; r *= X[ix[s]]
    for s in b.split('+'): Nn[ix[s], j] += 1
    rates.append(r)
f = sp.Lambda(X, Nn * sp.Matrix(rates))
x0 = sp.Matrix([sp.Rational(v) for v in e['x']])
def B(u, v):   # exact: f quadratic, B(u,v) = f(x0+u+v) - f(x0+u) - f(x0+v) + f(x0)
    F = lambda y: sp.Matrix(f(*list(y)))
    return F(x0 + u + v) - F(x0 + u) - F(x0 + v) + F(x0)
A = Pp * J * P
q0 = A.nullspace()[0]
sol, par = A.gauss_jordan_solve(q0); q1 = sol.subs({s: 0 for s in par})
p1 = A.T.nullspace()[0]
sol, par = A.T.gauss_jordan_solve(p1); p0 = sol.subs({s: 0 for s in par})
c = (q0.T * p0)[0, 0]; p0, p1 = p0 / c, p1 / c
q1 = q1 - (q1.T * p0)[0, 0] * q0
Br = lambda u, v: Pp * B(P * u, P * v)
a = sp.Rational(1, 2) * (p1.T * Br(q0, q0))[0, 0]
b = (p0.T * Br(q0, q0))[0, 0] + (p1.T * Br(q0, q1))[0, 0]
print('b =', b, ' sign(ab) =', sp.sign(a * b))
