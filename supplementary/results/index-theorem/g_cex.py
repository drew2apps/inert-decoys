"""K2 counterexample check: a conservative 4-species network with a saddle where no inert single-species decoy gives an
imaginary pair. (1) exact Q2 decision with both implementations (flint fast route and check `stable-core-firing` pure-Fraction Sturm route);
(2) adj(J) = kappa k l^T identity: kernel vector k sign-definite on supp(l); (3) all positive steady states in the class
(numerical, sympy nroots on a resultant-free 1-D reduction when possible, else multistart Newton)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json
from fractions import Fraction as Fr
import numpy as np, sympy as sp
import gfast, glib
SRC, IDX = (sys.argv[1], int(sys.argv[2])) if len(sys.argv) > 2 else ('random_s1.json', 0)
c = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), SRC)))['cases'][IDX]
S = c['species']; rx = [tuple(r) for r in c['rx']]; N, Y = glib.thmD.mats(S, rx)
x = [Fr(e) for e in c['x']]; v = [Fr(e) for e in c['v']]
print('reactions', rx, '\nweights l', c['l'])
assert all(sum(N[a][b] * v[b] for b in range(len(rx))) == 0 for a in range(len(S)))
a = gfast.analyse(S, N, Y, x, v); print('fast: cl', a['cl'], 'p0', a['p0'], 'nR(p)', gfast.n_rhp(a['P']), {X: e['fires'] for X, e in a['per'].items()})
b = glib.analyse(S, N, Y, x, v); print('slow (Sturm): ', {X: e['fires'] for X, e in b['per'].items()}, 'r0>0:', {X: e['r0'] > 0 for X, e in b['per'].items()})
J = sp.Matrix(gfast.jac(N, Y, v, x)); k = J.nullspace(); print('dim ker J', len(k), 'kernel vector', list(k[0].T), 'signs', [sp.sign(e) for e in k[0]])
# steady states in the class: k-rates from v/x^Y
kk = [v[j] / np.prod([float(x[s]) ** Y[s][j] for s in range(len(S))]) for j in range(len(rx))]
kk = [v[j] / sp.prod([sp.Rational(x[s].numerator, x[s].denominator) ** Y[s][j] for s in range(len(S))]) for j in range(len(rx))]
X = sp.symbols('x0:%d' % len(S))
f = [sum(N[i][j] * kk[j] * sp.prod([X[s] ** Y[s][j] for s in range(len(S))]) for j in range(len(rx))) for i in range(len(S))]
l = c['l']; T = sum(l[i] * sp.Rational(x[i].numerator, x[i].denominator) for i in range(len(S)))
eqs = f[:-1] + [sum(l[i] * X[i] for i in range(len(S))) - T]
# drop one dependent equation: choose a rank-(n-1) subset
for drop in range(len(S)):
    sys_ = [f[i] for i in range(len(S)) if i != drop] + [sum(l[i] * X[i] for i in range(len(S))) - T]
    G = sp.groebner(sys_, *X, order='lex')
    uni = G.exprs[-1]
    if uni.free_symbols == {X[-1]}: break
roots = sp.Poly(uni, X[-1]).nroots(n=30)
sols = []
for r in roots:
    if abs(sp.im(r)) > 1e-20 or sp.re(r) <= 0: continue
    sub = {X[-1]: sp.re(r)}
    # back substitute: remaining basis elements linear in other variables typically
    vals = dict(sub)
    for g in reversed(G.exprs[:-1]):
        fs = [s for s in g.free_symbols if s not in vals]
        if len(fs) == 1:
            ss = sp.Poly(g.subs(vals), fs[0]).nroots(n=30)
            cand = [sp.re(q) for q in ss if abs(sp.im(q)) < 1e-20]
            if cand: vals[fs[0]] = cand[0]
    if len(vals) == len(S): sols.append([float(vals[s]) for s in X])
print('univariate degree', sp.Poly(uni, X[-1]).degree())
pos = [s for s in sols if all(e > 0 for e in s) and max(abs(float(ff.subs(dict(zip(X, s))))) for ff in f) < 1e-8]
print('positive steady states in class:', len(pos))
for s in pos:
    Jn = np.array([[float(sp.diff(ff, X[j]).subs(dict(zip(X, s)))) for j in range(len(S))] for ff in f])
    ev = np.linalg.eigvals(Jn); print([round(e, 6) for e in s], 'eigs', np.round(ev, 5))
json.dump(dict(case=c, kernel=[str(e) for e in k[0]], steady_states=pos), open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'K2_' + SRC.replace('.json', '') + '_%d.json' % IDX), 'w'), indent=1)
