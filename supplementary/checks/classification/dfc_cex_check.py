"""Independent check of the DFC counterexample: build the extended Jacobian (core + decoy on E) directly from
mass-action rates at the state, with binder parameters from the quadrant formulas, and compute its spectrum (mpmath)."""
import json, mpmath as mp, sympy as sp
mp.mp.dps = 50
d = json.load(open('dfc_counterexample.json'))
names = ['M','Mp','Mpp','E','F','ME','MpE','MppF','MpF']
a, b = mp.mpf(sp.Rational(d['a']).p)/sp.Rational(d['a']).q, mp.mpf(sp.Rational(d['b']).p)/sp.Rational(d['b']).q
h = [mp.mpf(sp.Rational(z).p)/sp.Rational(z).q for z in d['h']]
x = [1/z for z in h]
v = [a, a, b, b, b, b, a, a]
R = [({'M':1,'E':1},{'ME':1}),({'ME':1},{'Mp':1,'E':1}),({'Mp':1,'E':1},{'MpE':1}),({'MpE':1},{'Mpp':1,'E':1}),
     ({'Mpp':1,'F':1},{'MppF':1}),({'MppF':1},{'Mp':1,'F':1}),({'Mp':1,'F':1},{'MpF':1}),({'MpF':1},{'M':1,'F':1})]
# rate constants k_j = v_j / x^{y_j}
k = []
for j, (re_, pr) in enumerate(R):
    k.append(v[j]/mp.fprod([x[names.index(s)]**c for s, c in re_.items()]))
p = [mp.mpf(sp.Rational(z).p)/sp.Rational(z).q for z in d['p']]; r = [mp.mpf(sp.Rational(z).p)/sp.Rational(z).q for z in d['r']]
w = mp.sqrt(mp.mpf(sp.Rational(d['omega2']).p)/sp.Rational(d['omega2']).q)
Phi = mp.polyval(p, 1j*w)/mp.polyval(r, 1j*w)
beta = w*(-mp.re(Phi))/mp.im(Phi); alpha = mp.im(Phi)*(beta**2 + w**2)/w
print('Phi(i w) =', mp.nstr(Phi, 8), ' alpha', mp.nstr(alpha, 8), ' beta', mp.nstr(beta, 8))
X = names.index('E'); xX = x[X]
kon = beta/(2*xX); koff = beta - kon*xX; z = alpha/kon; c = kon*xX*z/koff
print('realisation: kon', mp.nstr(kon, 6), 'koff', mp.nstr(koff, 6), 'z', mp.nstr(z, 6), 'xXZ', mp.nstr(c, 6))
# extended system species: 9 core + XZ + Z ; numerical Jacobian by exact differentiation of mass action
allx = x + [c, z]
def f(y):
    rates = [k[j]*mp.fprod([y[names.index(s)]**cc for s, cc in R[j][0].items()]) for j in range(8)]
    dy = [mp.mpf(0)]*11
    for j, (re_, pr) in enumerate(R):
        for s, cc in re_.items(): dy[names.index(s)] -= cc*rates[j]
        for s, cc in pr.items(): dy[names.index(s)] += cc*rates[j]
    wb = kon*y[X]*y[10] - koff*y[9]
    dy[X] -= wb; dy[10] -= wb; dy[9] += wb
    return dy
print('max |f| at state:', mp.nstr(max(abs(t) for t in f(allx)), 5))
J = mp.matrix(11, 11)
for jj in range(11):
    J[:, jj] = mp.matrix(mp.diff(lambda t: f(allx[:jj] + [t] + allx[jj+1:]), allx[jj]) if False else [0]*11)
# analytic Jacobian instead of diff
for i in range(11):
    for jj in range(11): J[i, jj] = 0
for j, (re_, pr) in enumerate(R):
    rate = k[j]*mp.fprod([allx[names.index(s)]**cc for s, cc in re_.items()])
    for s, cc in re_.items():
        col = names.index(s); dr = rate*cc/allx[col]
        for t_, ct in re_.items(): J[names.index(t_), col] -= ct*dr
        for t_, ct in pr.items(): J[names.index(t_), col] += ct*dr
for col, dr in [(X, kon*z), (10, kon*xX), (9, -koff)]:
    J[X, col] -= dr; J[10, col] -= dr; J[9, col] += dr
ev = mp.eig(J, left=False, right=False)
ev = sorted(ev, key=lambda e: abs(e))
print('omega =', mp.nstr(w, 12))
print('eigenvalues (11):', [mp.nstr(e, 10) for e in ev])
