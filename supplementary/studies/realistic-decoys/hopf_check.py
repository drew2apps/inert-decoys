"""Hopf checks at a design point (from frontier.json): extended steady state, spectrum, transversality in the decoy
total Z_tot (other totals fixed), and simulation on both sides of the crossing. Usage: python3 hopf_check.py X key"""
import sys, json, numpy as np; sys.path.insert(0, '.'); import rdlib as L
from scipy.integrate import solve_ivp
from scipy.linalg import null_space
X, key = sys.argv[1], sys.argv[2]
r = json.load(open('frontier.json'))[X][key]
x = L.ss(*r['free']); kon = r['kon_per_M_s'] / 1e9; koff = r['koff']; xX = x[L.IX[X]]
z = r['alpha'] / kon; XZ = kon * xX * z / koff
sp, Nm, Ym, k = L.ext_network(X, kon, koff)
xe = np.concatenate([x, [z, XZ]])
print(X, key, 'residual', np.abs(L.rhs(xe, Nm, Ym, k)).max())
W = null_space(Nm.T).T  # conservation laws (rows)
Tt = W @ xe
def spectrum(xs):
    ev = np.linalg.eigvals(L.jac(xs, Nm, Ym, k)); ev = ev[np.argsort(np.abs(ev))][W.shape[0]:]
    return ev[np.argsort(-ev.real)]
ev = spectrum(xe); print('leading eigenvalues', np.round(ev[:4], 7), 'w target', r['w'])
iz = sp.index('Z'); izx = sp.index('XZ')
def solve_ss(Tnew, x0):
    xs = x0.copy()
    for it in range(100):
        F = np.concatenate([L.rhs(xs, Nm, Ym, k), W @ xs - Tnew])
        Jm = np.vstack([L.jac(xs, Nm, Ym, k), W])
        dx = np.linalg.lstsq(Jm, -F, rcond=None)[0]; xs = np.maximum(xs + dx, xs * 1e-3)
        if np.abs(dx).max() < 1e-12 * max(1, np.abs(xs).max()): break
    return xs
# direction in totals that changes only Z_tot: add dz to Z and keep other totals: perturb Tt by W @ e_Z
dT = W[:, iz]
res = []
for eps in [-0.02, -0.01, -0.005, 0, 0.005, 0.01, 0.02]:
    xs = solve_ss(Tt + eps * (z + XZ) * dT, xe); e = spectrum(xs)
    res.append((eps, float(e[0].real), float(abs(e[0].imag)), float(e[2].real) if len(e) > 2 else None, float(np.abs(L.rhs(xs, Nm, Ym, k)).max())))
    print(f"Ztot x(1{eps:+.3f}): lead Re {e[0].real:+.3e} Im {abs(e[0].imag):.3e}; next Re {e[2].real:+.3e}; resid {res[-1][-1]:.1e}")
# simulate on the unstable side (whichever eps gives Re>0)
side = [q for q in res if q[1] > 0]
out = dict(X=X, key=key, design=r, spectrum0=[[float(v.real), float(v.imag)] for v in ev[:6]], scan=res)
def sim(eps, T=None):
    xs0 = solve_ss(Tt + eps * (z + XZ) * dT, xe)
    per = 2 * np.pi / r['w']; T = T or 60 * per
    from scipy.linalg import orth
    V = orth(Nm); v = V @ np.sin(np.arange(V.shape[1]) + 1.0); x0 = xs0 + 1e-3 * np.abs(xs0).min() * v / np.abs(v).max()  # perturbation within the stoichiometric class
    sol = solve_ivp(lambda t, y: L.rhs(np.maximum(y, 0), Nm, Ym, k), (0, T), x0, method='LSODA', rtol=1e-9, atol=1e-9, dense_output=True)
    tt = np.linspace(0.8 * T, T, 4000); y = sol.sol(tt)
    ipp = sp.index('Mpp'); amp = y[ipp].max() - y[ipp].min()
    # period from zero crossings of Mpp - mean
    s = y[ipp] - y[ipp].mean(); zc = tt[1:][(s[:-1] < 0) & (s[1:] >= 0)]
    P = float(np.mean(np.diff(zc))) if len(zc) > 2 else None
    return dict(eps=eps, Mpp_amp_nM=float(amp), Mpp_mean_nM=float(y[ipp].mean()), period_min=None if P is None else P / 60, bound_frac_mean=float(np.mean(y[izx] / (y[izx] + y[sp.index(X)]))))
sims = []
for eps in ([0.005, 0.01, 0.02] if side and side[0][0] > 0 else [-0.005, -0.01, -0.02]) + ([-0.01] if side and side[0][0] > 0 else [0.01]):
    s = sim(eps); sims.append(s); print('sim', s, flush=True)
out['sims'] = sims
json.dump(out, open(f'hopf_{X}_{key}.json', 'w'), indent=1, default=float)
