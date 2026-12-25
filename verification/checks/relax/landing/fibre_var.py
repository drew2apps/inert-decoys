"""feasibility of a validated fibre tube. Fibre from fold A (u=u_A) started at y_A - s v (departing side),
integrated with its variational equation; report transit time to the certified basin and max ||Phi||_2 and the
transverse amplification (Phi restricted to the complement of the flow direction at the start)."""
import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_STUDY = _os.environ.get('STUDY_DIR', _os.path.join(_HERE, '..', '..', 'studies', 'certified-cycle'))

import sys, json, numpy as np
sys.path.insert(0, _STUDY)
import fastsys
from scipy.integrate import solve_ivp
import mpmath as mp
mp.mp.dps = 30
exec(open(_os.path.join(_HERE, 'indep2.py')).read().split("print('fold A")[0])
B = json.load(open(_os.path.join(_HERE, 'basins.json')))
def red(x): return np.array([float(x[i]) for i in (1,2,5,6,7,8)])
for lab, f, sgn, key in [('A->low', fA, -1, 'low target at u_A'), ('B->high', fB, +1, 'high target at u_B')]:
    uu = float(f[9]); y = red(f); J = np.array(fastsys.jac(list(y), uu), float)
    ev, V = np.linalg.eig(J); vv = np.real(V[:, np.argmin(abs(ev))])
    P = np.array(B[key]['P']); ys = np.array(B[key]['ystar']); rmax = B[key]['rmax']
    def rhs(t, Z):
        z = Z[:6]; Ph = Z[6:].reshape(6, 6)
        Jz = np.array(fastsys.jac(list(z), uu), float)
        return np.concatenate([fastsys.fast(list(z), uu), (Jz @ Ph).ravel()])
    def inbasin(t, Z): e = Z[:6]-ys; return np.sqrt(e @ P @ e) - 0.5*rmax
    inbasin.terminal = True
    for s in (0.05, 0.2):
        z0 = y + sgn*s*vv
        sol = solve_ivp(rhs, (0, 5e4), np.concatenate([z0, np.eye(6).ravel()]), method='Radau', rtol=1e-10, atol=1e-13, events=inbasin, dense_output=True)
        T = sol.t[-1]
        ts = np.linspace(0, T, 2000); norms = [np.linalg.norm(sol.sol(t)[6:].reshape(6, 6), 2) for t in ts]
        f0 = np.array(fastsys.fast(list(z0), uu)); n0 = f0/np.linalg.norm(f0)
        Q, _ = np.linalg.qr(np.column_stack([n0, np.eye(6)]))   # Q[:,0] ~ flow dir; Q[:,1:6] transverse
        PhiT = sol.y[6:, -1].reshape(6, 6)
        trans = np.linalg.norm(PhiT @ Q[:, 1:6], 2)
        print(lab, 's', s, 'transit time to half-basin %.1f' % T, 'event hit', len(sol.t_events[0]) > 0,
              'max||Phi|| %.3e' % max(norms), '||Phi(T)|| %.3e' % norms[-1], 'transverse ||Phi(T) Pi|| %.3e' % trans, flush=True)
