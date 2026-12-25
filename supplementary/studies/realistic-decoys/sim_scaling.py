"""Simulation checks of Hopf criticality. Mode 'sqrt': long runs on the unstable side at decreasing distance, amplitude
should scale like sqrt(distance) (supercritical). Mode 'hyst': start on the large cycle from the unstable side, move to the
stable side; persistence of the cycle indicates a subcritical Hopf. Usage: python3 sim_scaling.py X key mode"""
import sys, json, numpy as np; sys.path.insert(0, '.'); import rdlib as L
from scipy.integrate import solve_ivp
from scipy.linalg import null_space, orth
X, key, mode = sys.argv[1:4]
r = json.load(open('frontier.json'))[X][key]
x = L.ss(*r['free']); kon = r['kon_per_M_s'] / 1e9; koff = r['koff']; xX = x[L.IX[X]]
z = r['alpha'] / kon; XZ = kon * xX * z / koff
sp, Nm, Ym, k = L.ext_network(X, kon, koff); xe = np.concatenate([x, [z, XZ]])
W = null_space(Nm.T).T; Tt = W @ xe; iz = sp.index('Z'); dT = W[:, iz]; V = orth(Nm); ipp = sp.index('Mpp')
def solve_ss(Tn, x0):
    xs = x0.copy()
    for _ in range(100):
        F = np.concatenate([L.rhs(xs, Nm, Ym, k), W @ xs - Tn]); Jm = np.vstack([L.jac(xs, Nm, Ym, k), W])
        dx = np.linalg.lstsq(Jm, -F, rcond=None)[0]; xs = np.maximum(xs + dx, xs * 1e-3)
        if np.abs(dx).max() < 1e-12 * max(1, np.abs(xs).max()): break
    return xs
f = lambda t, y: L.rhs(np.maximum(y, 0), Nm, Ym, k)
per = 2 * np.pi / r['w']
def run(y0, T):
    s = solve_ivp(f, (0, T), y0, method='LSODA', rtol=1e-10, atol=1e-10, dense_output=True)
    tt = np.linspace(T - 10 * per, T, 3000); y = s.sol(tt); return y[:, -1], float(y[ipp].max() - y[ipp].min())
out = []
if mode == 'sqrt':
    eps_list = [-0.0025, -0.005, -0.01] if json.load(open(f'hopf_{X}_{key}.json'))['scan'][0][1] > 0 else [0.0025, 0.005, 0.01]
    for e in eps_list:
        xs = solve_ss(Tt + e * (z + XZ) * dT, xe); v = V @ np.cos(np.arange(V.shape[1])); y0 = xs + 0.02 * xs[ipp] * v / np.abs(v).max()
        y, a = run(y0, 400 * per); out.append((e, a)); print('eps', e, 'Mpp amplitude', a, flush=True)
    print('ratios a(2e)/a(e):', [out[i + 1][1] / out[i][1] for i in range(len(out) - 1)], '(sqrt 2 = 1.414)')
else:
    sc = json.load(open(f'hopf_{X}_{key}.json'))['scan']; up = 1 if [q for q in sc if q[1] > 0][0][0] > 0 else -1
    xs = solve_ss(Tt + up * 0.005 * (z + XZ) * dT, xe); y, a = run(xs + 0.01 * xs, 100 * per)
    # project onto the new class by shifting Z only (adds decoy) -> move to stable side
    for e in [up * 0.0025, 0.0, -up * 0.0025, -up * 0.005]:
        y = y.copy(); y[iz] += (e - (up * 0.005 if not out else out[-1][0])) * (z + XZ)
        y, a = run(y, 100 * per); out.append((e, a)); print('eps', e, 'Mpp amplitude after 100 periods', a, flush=True)
json.dump(dict(X=X, key=key, mode=mode, out=out), open(f'sim_{mode}_{X}_{key}.json', 'w'))
