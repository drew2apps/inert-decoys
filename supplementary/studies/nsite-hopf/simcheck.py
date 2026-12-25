"""Independent sanity check of supercriticality (float simulation, not a proof): on the unstable side of the crossing,
a small stable cycle whose amplitude grows like sqrt(distance). Usage: python3 simcheck.py cert_3site_irreversible.json"""
import sys, json, numpy as np
from fractions import Fraction as Fr
from scipy.integrate import solve_ivp
sys.path.insert(0, '.')
import nlib as L
d = json.load(open(sys.argv[1])); n = d['n']; rev = d['binding']; rev = 'all' if rev == 'all' else set(rev)
net = L.nsite(n, rev); x0 = [Fr(d['concentrations'][s]) for s in net['sp']]; v = [Fr(d['fluxes'][r[2]]) for r in net['rx']]
j = net['idx']['M0']; ts = float(d['t_star'])
Y, N = L.matrices(net); Y = np.array(Y, float); N = np.array(N, float)
def amp(delta, T=3e7):
    xx = list(x0); xx[j] = Fr(1) / Fr(ts * (1 + delta)); k = np.array([float(q) for q in L.rates(net, xx, v)])
    xs = np.array([float(q) for q in xx])
    f = lambda t, z: N @ (k * np.prod(np.maximum(z, 0)[None, :] ** Y.T, axis=1))
    z0 = xs.copy(); z0[net['idx']['M1']] *= 1.001; z0[j] -= xs[net['idx']['M1']] * 0.001  # same class
    sol = solve_ivp(f, (0, T), z0, method='LSODA', rtol=1e-9, atol=1e-14, dense_output=True)
    tt = np.linspace(0.75 * T, T, 20000); y = sol.sol(tt)[net['idx']['M1']]
    return (y.max() - y.min()) / xs[net['idx']['M1']]
for dl in (-0.01, -0.04, +0.01):
    print('delta %+.3f  relative peak-to-peak amplitude of M1 over last quarter: %.4g' % (dl, amp(dl)))
