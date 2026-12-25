"""Independent re-derivation of the fast-recycling limit of the downstream one-site layer's load on X.
Independent code: partner species order (N0, C, N1, G, D); fluxes fixed; x_N1 = x_D = eps."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
l, e = sp.symbols('lambda epsilon', positive=True)
xX, xN0, xC, xG, c, u = sp.symbols('x_X x_N0 x_C x_G c u', positive=True)
sps = ['X', 'N0', 'C', 'N1', 'G', 'D']
x = dict(X=xX, N0=xN0, C=xC, N1=e, G=xG, D=e)
rx = [({'X':1,'N0':1},{'C':1}, c+u), ({'C':1},{'N1':1,'X':1}, c), ({'C':1},{'N0':1,'X':1}, u),
      ({'N1':1,'G':1},{'D':1}, c), ({'D':1},{'N0':1,'G':1}, c)]
I = {s:i for i,s in enumerate(sps)}; J = sp.zeros(6,6)
for a, b, f in rx:
    net = {}
    for s, k in a.items(): net[s] = net.get(s,0)-k
    for s, k in b.items(): net[s] = net.get(s,0)+k
    for s, k in a.items():
        for s2, k2 in net.items(): J[I[s2], I[s]] += k2*k*f/x[s]
# steady: every species balanced
print('fluxes balance:', all(sp.simplify(sum((b.get(s,0)-a.get(s,0))*f for a,b,f in rx))==0 for s in sps))
delta = J[0,0]; bT = J[0,1:]; cv = J[1:,0]; D = J[1:,1:]
L = l*sp.eye(5) - D
q = sp.factor(L.det())
num = sp.expand(-delta*q - (bT*L.adjugate()*cv)[0,0])      # g = num / q
g = sp.cancel(num/q)
print('q_eps(l) =', q)
alpha = (c+u)/xX; beta = (c+u)/xN0 + (c+u)/xC
g0 = sp.cancel(sp.limit(g, e, 0))
print('lim g =', sp.factor(g0), '  equals alpha l/(l+beta):', sp.simplify(g0 - alpha*l/(l+beta)) == 0)
print('g(0) at eps>0:', sp.simplify(g.subs(l, 0)))
# eps-expansion of g at fixed l: first-order correction
g1 = sp.simplify(sp.diff(g, e).subs(e, 0))
print('d g/d eps at eps=0:', sp.factor(g1))
# roots of q_eps: zero multiplicity, slow root and fast roots
qp = sp.Poly(sp.numer(sp.together(q)), l)
print('q zero-multiplicity:', min(m for (m,) in qp.monoms()))
qr = sp.Poly(sp.cancel(qp.as_expr()/l**2), l)
cf = [sp.simplify(z) for z in qr.all_coeffs()]
print('reduced q degree', qr.degree())
# slow root: as eps->0 the eps^2-scaled cubic should -> (const)*(l+beta)
sc = [sp.simplify(sp.limit(z*e**2, e, 0)) for z in cf]
print('eps^2 * reduced q coeffs -> ', sc, ' ratio of last two = beta?', sp.simplify(sc[-1]/sc[-2] - beta) == 0)
# numeric sanity at a point: fast roots ~ -1/eps
vals = {xX: sp.Rational(7,64), xN0: 3, xC: 2, xG: 1, c: sp.Rational(1,10), u: sp.Rational(1,20), e: sp.Rational(1,1000)}
print('numeric reduced-q roots at eps=1e-3:', [sp.N(r, 6) for r in sp.Poly(qr.as_expr().subs(vals), l).nroots()], ' beta =', sp.N(beta.subs(vals), 6))
