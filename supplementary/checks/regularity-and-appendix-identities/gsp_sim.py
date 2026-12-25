"""Slow-binder simulations at the NINE + (MpE + Z <-> MpEZ) example. kon, koff multiplied by eps (steady state
unchanged: same x, z = xz = 8). Integrate (LSODA, rtol 1e-9) from a small perturbation of the saddle, discard
transients, report period and range of the bound fraction u = xz/(z+xz) and of Mpp."""
import numpy as np, sys, json
from scipy.integrate import solve_ivp
x0 = [1, 0.25, 1, 2, 1, 4, 2, 4, 1]   # the paper's exact saddle (same as nine_example.py)
k = [2, 1, 1, 0.25, 0.5, 0.125, 16, 4]
KON, KOFF = 1/148, 1/74
def f(t, x, kon, koff):
    M, Mp, Mpp, E, F, ME, MpE, MppF, MpF, Z, MpEZ = x
    r = [k[0]*M*E, k[1]*ME, k[2]*Mp*E, k[3]*MpE, k[4]*Mpp*F, k[5]*MppF, k[6]*Mp*F, k[7]*MpF]
    b = kon*MpE*Z - koff*MpEZ
    return [-r[0]+r[7], r[1]-r[2]+r[5]-r[6], r[3]-r[4], -r[0]+r[1]-r[2]+r[3], -r[4]+r[5]-r[6]+r[7],
            r[0]-r[1], r[2]-r[3]-b, r[4]-r[5], r[6]-r[7], -b, b]
out = {}
base = np.array([float(v) for v in x0] + [8.0, 8.0])
for eps in [1.0, 0.3, 0.1, 0.03, 0.01]:
    kon, koff = KON*eps, KOFF*eps
    y0 = base.copy(); y0[1] += 1e-3; y0[0] -= 1e-3      # keep substrate total
    T = 4000/eps
    sol = solve_ivp(f, (0, T), y0, args=(kon, koff), method='LSODA', rtol=1e-9, atol=1e-12, dense_output=True)
    t = np.linspace(T/2, T, 200001); Y = sol.sol(t)
    u = Y[10]/(Y[9]+Y[10]); mpp = Y[2]
    amp = mpp.max() - mpp.min()
    # period from upward crossings of the mean of Mpp
    m = 0.5*(mpp.max()+mpp.min()); idx = np.where((mpp[:-1] < m) & (mpp[1:] >= m))[0]
    per = float(np.mean(np.diff(t[idx]))) if len(idx) > 2 else None
    out[eps] = {'Mpp_range': [float(mpp.min()), float(mpp.max())], 'u_range': [float(u.min()), float(u.max())],
                'period': per, 'period_times_eps': per*eps if per else None, 'success': bool(sol.success)}
    print(eps, out[eps], flush=True)
json.dump(out, open('gsp_sim.json', 'w'), indent=1)
