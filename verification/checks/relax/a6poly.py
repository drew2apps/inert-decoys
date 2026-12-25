"""a6 (constant coefficient of the reduced characteristic polynomial of the fast/core system) as an exact
polynomial in the 9 core concentrations: a6 = sum of the 6x6 principal minors of J (coefficient of lambda^3,
sign (-1)^6). Writes a6_core.txt (sympy srepr-free string)."""
import sys, os, itertools, time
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
def det_bareiss(M):
    return sp.expand(M.det(method='bareiss'))
t0 = time.time(); acc = 0
for S in itertools.combinations(range(n), 6):
    acc += det_bareiss(J.extract(list(S), list(S)))
a6 = sp.expand(acc)
print('terms', len(sp.Add.make_args(a6)), 'time', round(time.time() - t0, 1))
open('a6_core.txt', 'w').write(str(a6))
