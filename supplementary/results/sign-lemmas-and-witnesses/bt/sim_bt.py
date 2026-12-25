"""Simulation near the low-frequency Hopf point (w = 1/100) of the double-zero example (study `sign-lemmas-and-witnesses`).
Vary alpha = kon*z through z only (core steady state unchanged); integrate the full 11-species ODE."""
import json, sys, os, math
import numpy as np
from fractions import Fraction as Fr
from scipy.integrate import solve_ivp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'decoy-criterion'))
import qlib
from hopf_l1 import ext_point
e = json.load(open(sys.argv[1])); wq = Fr(sys.argv[2]) if len(sys.argv) > 2 else Fr(1, 100)
nc = len(e['species']) - 2
sp0, rx0 = e['species'][:nc], [tuple(r) for r in e['reactions'][:-2]]
k0, x0 = [Fr(v) for v in e['k'][:-2]], [Fr(v) for v in e['x'][:nc]]
X = e['species'][-1][:-1]
N, Y = qlib.matrices(sp0, rx0)
v = [k0[r] * math.prod([x0[s] ** Y[s][r] for s in range(nc)]) for r in range(len(rx0))]
J = qlib.jac(N, Y, v, x0)
p, r = qlib.charpoly(J), qlib.charpoly(qlib.minor(J, sp0.index(X)))
re, im = qlib.phi(p, r, wq)
beta = wq * (-re) / im; alpha = im * (beta * beta + wq * wq) / wq
res = []
for fac in [0.99, 1.01, 0.995, 1.005, 0.98, 1.02]:
    a = alpha * Fr(fac)
    s2, r2, k2, x2 = ext_point(sp0, rx0, k0, x0, X, a, beta)
    ix = {s: i for i, s in enumerate(s2)}
    rx = [([ix[t] for t in a_.split('+')], [ix[t] for t in b_.split('+')]) for a_, b_ in r2]
    kk = np.array([float(Fr(t)) for t in k2]); xs = np.array([float(Fr(t)) for t in x2])
    n = len(s2)
    def f(t, y):
        dy = np.zeros(n)
        for j, (R, Pr) in enumerate(rx):
            rate = kk[j] * np.prod(y[R])
            dy[R] -= rate; dy[Pr] += rate
        return dy
    def jac(t, y):
        Jm = np.zeros((n, n))
        for j, (R, Pr) in enumerate(rx):
            for q in R:
                d = kk[j] * np.prod([y[o] for o in R if o != q]) if len(R) > 1 else kk[j]
                Jm[R, q] -= d; Jm[Pr, q] += d
        return Jm
    Jn = jac(0, xs); ev = np.linalg.eigvals(Jn); mx = max(ev.real[np.abs(ev) > 1e-9])
    # perturb within the stoichiometric class: move 1% of MpE into Mpp+E (keeps all totals)
    y0 = xs.copy(); d = 0.01 * xs[ix[X]]; y0[ix[X]] -= d
    if X == 'MpE': y0[ix['Mpp']] += d; y0[ix['E']] += d
    T = 300 * 2 * math.pi / float(wq)
    sol = solve_ivp(f, (0, T), y0, method='LSODA', jac=jac, rtol=1e-10, atol=1e-13, dense_output=True)
    tt = np.linspace(0.8 * T, T, 20000); yy = sol.sol(tt)[ix['Mpp']]
    tt2 = np.linspace(0.5 * T, 0.6 * T, 5000); yy2 = sol.sol(tt2)[ix['Mpp']]
    res.append((fac, float(mx), float(yy.max() - yy.min()), float(yy2.max() - yy2.min())))
    print('alpha factor %.3f  max Re(eig) %+.3e  Mpp peak-to-peak late %.4e  (mid %.4e)' % res[-1], flush=True)
json.dump(dict(w=str(wq), alpha=str(alpha), beta=str(beta), runs=res), open('sim_bt_%s.json' % str(wq).replace('/', '_'), 'w'), indent=1)
