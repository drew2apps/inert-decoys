import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from exact_tools import fires_exact, nR
t = sp.symbols('t')
p = [1, sp.Rational(5424,1000), sp.Rational(2775,1000), sp.Rational(348,1000), sp.Rational(-2037,1000)]
r = [1, sp.Rational(526,1000), sp.Rational(2719,1000), sp.Rational(1410,1000), sp.Rational(-156,1000)]
q = [r[i] + t*(p[i]-r[i]) for i in range(5)]
a1, a2, a3, a4 = q[1:]
D2 = sp.expand(a1*a2 - a3); D3 = sp.expand(a3*D2 - a1**2*a4)
for name, D in [('a1', sp.expand(a1)), ('Delta2', D2), ('Delta3', D3), ('a4', sp.expand(a4))]:
    P = sp.Poly(D, t); print(name, P.all_coeffs(), 'nonneg roots', [z for z in P.real_roots() if z >= 0])
print('nR(p)', nR(p), 'nR(r)', nR(r), 'fires', fires_exact(p, r))
from exact_tools import RI, sample_points
R, I = RI(p, r)
for u0 in sample_points([R, I]):
    if R.eval(u0) < 0 and I.eval(u0) > 0: print('witness u=omega^2 =', u0, float(u0)); break
