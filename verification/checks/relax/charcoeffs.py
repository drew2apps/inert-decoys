"""Exact coefficients a1..a6 of the reduced characteristic polynomial of the core (layer) Jacobian, as polynomials in
the 9 concentrations: a_k = (-1)^k * (sum of k x k principal minors of the 9x9 Jacobian).  Writes charcoeffs.txt."""
import sys, os, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from model import names, R, k
import sympy as sp
xs = sp.symbols(' '.join('x_' + s for s in names), positive=True)
n = 9
J = sp.zeros(n, n)
for j, (a, b) in enumerate(R):
    rate = k[j]*sp.Mul(*[xs[names.index(s)]**c for s, c in a.items()])
    for s, c in a.items():
        i = names.index(s); d = sp.diff(rate, xs[i])
        for t in set(list(a) + list(b)):
            J[names.index(t), i] += (b.get(t, 0) - a.get(t, 0))*d
out = []
for kk in range(1, 10):
    acc = 0
    for S in itertools.combinations(range(n), kk):
        acc += J.extract(list(S), list(S)).det(method='bareiss')
    out.append(sp.expand((-1)**kk*acc))
assert all(out[i] == 0 for i in (6, 7, 8)), 'three conservation laws'
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'charcoeffs.txt'), 'w').write('\n'.join(str(c) for c in out[:6]))
print('terms per a_k:', [len(sp.Add.make_args(c)) for c in out[:6]])
