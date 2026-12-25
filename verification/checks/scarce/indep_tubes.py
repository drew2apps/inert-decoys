# Recompute first-order tube sups; sample pointwise lower values of N(rho), N(h1), N(F/eps)
import sys, json, time
sys.path.insert(0, sys.argv[1])
import numpy as np
import certify as CT
from model import *
from model2 import *
from ival import IV
pp = CT.PARAMS['paper']; Pa = CT.rates_arb(pp); Pf = CT.rates_float(pp)
kE, kF = CT.kappas(pp)
for eps in (7e-8, 3e-6):
    t = time.time()
    rho0, _, _ = CT.sup_rho(Pa, CT.y_full(Pa), depth_max=5, tol=0.5)
    r0 = [eps * rho0[0] / float(kE) * (1 + 1e-9), eps * rho0[1] / float(kF) * (1 + 1e-9)]
    rho1, _, _ = CT.sup_rho(Pa, CT.y_tube(Pa, r0[0], r0[1]), depth_max=13, tol=0.25)
    print('eps', eps, 'rho0', rho0, 'rho1', rho1, 'rhat(1.05)', [rho1[0] / float(kE) * 1.05, rho1[1] / float(kF) * 1.05],
          f'{time.time()-t:.0f}s', flush=True)
# pointwise samples (float) of N(rho) over simplex^2 y, and N(h1)
rng = np.random.default_rng(1)
N = lambda a, b: abs(a) + abs(b) + abs(a + b)
mr = [0, 0]; mh = [0, 0]
for i in range(20000):
    X = rng.dirichlet([0.3, 0.3, 0.3])
    y = np.r_[rng.dirichlet([0.3] * 3)[:2], rng.dirichlet([0.3] * 3)[:2]]
    r = rho(Pf, X[0], X[2], list(y), X[1])
    mr = [max(mr[0], N(r[0], r[1])), max(mr[1], N(r[2], r[3]))]
    so = second_order(Pf, X[0], X[2], X[1]); h1 = so['h1']
    mh = [max(mh[0], N(h1[0], h1[1])), max(mh[1], N(h1[2], h1[3]))]
print('sampled max N(rho) over simplex', mr, ' sampled max N(h1)', mh, flush=True)
