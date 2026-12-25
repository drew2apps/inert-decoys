"""Exact (sympy) sign structure of p(0) and g(0) on NINE / NINE_R in convex parameters (h_i = 1/x_i > 0, ray weights
c_j >= 0). r(0) = p(0)/D* - g(0). If g(0) has all coefficients of one sign, G(0) = g(0)/p(0) has a fixed sign
relative to p(0). computed (one implementation, exact polynomial arithmetic)."""
import sys, os, sympy as sp
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'studies/dead-end-map'))
import nets
from f1lib import build, rays_exhaustive
base = sys.argv[1]
name, spc, rx = nets.make(base, [])
n, Y, N = build(spc, rx); r = len(rx)
rays = rays_exhaustive(N, r)
h = sp.symbols(f'h0:{n}', positive=True); c = sp.symbols(f'c0:{len(rays)}', positive=True)
v = [sum(c[k] * rays[k][j] for k in range(len(rays))) for j in range(r)]
Nm = sp.Matrix(N); Ym = sp.Matrix(Y)
J = Nm * sp.diag(*v) * Ym.T * sp.diag(*h)
lam = sp.Symbol('lam')
s = Nm.rank()
def coeff_low(M, k):
    """coefficient of lam^k of det(lam I - M) / lam^(n-s): returns poly constant term of the reduced charpoly."""
    cp = M.charpoly(lam).all_coeffs()  # highest first, length n+1
    return sp.expand(cp[-(n - s) - 1 + 0])  # coefficient of lam^(n-s)
# p(0) of the class = coefficient of lam^(n-s) of det(lam I - J)
cp = J.charpoly(lam).all_coeffs()
p0 = sp.expand(cp[n - (n - s)])  # index: cp[i] is coeff of lam^(n-i); want lam^(n-s) -> i = s
def signs(P):
    P = sp.Poly(P, *h, *c); cs = P.coeffs()
    return sum(1 for x in cs if x > 0), sum(1 for x in cs if x < 0)
print(base, 's =', s, 'p0 terms (+,-):', signs(p0))
for X, Yn in nets.TWO_DEAD:
    i, j = spc.index(X), spc.index(Yn)
    # augmented with D, w = 1, D* = 1: z_D = -1 (h_D = 1)
    Ja = sp.zeros(n + 1, n + 1); Ja[:n, :n] = J
    u = sp.zeros(n + 1, 1); u[i] -= 1; u[j] -= 1; u[n] += 1
    z = sp.zeros(1, n + 1); z[i] += h[i]; z[j] += h[j]; z[n] -= 1
    # the class of the augmented net has dim s+1; constant term = coeff of lam^(n+1-(s+1)) = lam^(n-s)
    # q_w(0) = w r(0); with w = 1: r(0) = p0/D* - g0 with D* = 1 -> g0 = p0 - r0
    cpa = (Ja + u * z).charpoly(lam).all_coeffs()
    r0 = sp.expand(cpa[s + 1])
    g0 = sp.expand(p0 - r0)
    print(f'{X}+{Yn}: g0 terms (+,-) {signs(g0)}', flush=True)
