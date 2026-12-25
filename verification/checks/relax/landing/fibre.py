"""fast fibres from the folds at exactly u=u_A / u_B in the 6-dim layer problem (fastsys coordinates),
started on the kernel direction +-s v; landing point, transit time, and logarithmic norms along the fibre."""
import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_STUDY = _os.environ.get('STUDY_DIR', _os.path.join(_HERE, '..', '..', 'studies', 'certified-cycle'))

import sys, numpy as np, mpmath as mp
sys.path.insert(0, _STUDY)
import fastsys
from scipy.integrate import solve_ivp
mp.mp.dps = 30
exec(open(_os.path.join(_HERE, 'indep2.py')).read().split("print('fold A")[0])   # reuse folds fA,fB
def red(x): return [float(x[i]) for i in (1,2,5,6,7,8)]   # Mp,Mpp,ME,MpE,MppF,MpF
res = {}
for lab, f in [('A', fA), ('B', fB)]:
    uu = float(f[9]); y = np.array(red(f))
    J = np.array(fastsys.jac(list(y), uu), float)
    ev, V = np.linalg.eig(J); i0 = np.argmin(abs(ev)); vv = np.real(V[:, i0])
    print(lab, 'u', uu, 'eigs', np.sort_complex(ev))
    rhs = lambda t, z: fastsys.fast(list(z), uu)
    for sgn in (+1, -1):
        for s in (5e-2, 1e-2):
            z0 = y + sgn*s*vv
            sol = solve_ivp(rhs, (0, 1e5), z0, method='Radau', rtol=1e-11, atol=1e-13, dense_output=True)
            zf = sol.y[:, -1]
            dist0 = np.linalg.norm(zf - y)
            # time to get within 1e-6 of final
            tt = sol.t; d = np.linalg.norm(sol.y - zf[:, None], axis=0)
            t_in = tt[np.argmax(d < 1e-3*np.linalg.norm(zf-y)+1e-12)] if dist0 > 1e-2 else None
            print(' ', lab, 'sgn', sgn, 's', s, 'end Mpp %.6f' % zf[1], '|f(end)| %.1e' % np.linalg.norm(fastsys.fast(list(zf), uu)), 'dist from fold %.3f' % dist0, 't_arrive', t_in)
            if dist0 > 1e-2 and s == 1e-2:
                ts = np.linspace(0, t_in*1.5, 3000); Z = sol.sol(ts)
                mu2 = []
                for j in range(len(ts)):
                    Jj = np.array(fastsys.jac(list(Z[:, j]), uu), float)
                    mu2.append(np.max(np.linalg.eigvalsh((Jj+Jj.T)/2)))
                mu2 = np.array(mu2)
                # weighted norm from eigenvectors at the target
                Jt = np.array(fastsys.jac(list(zf), uu), float); et, Vt = np.linalg.eig(Jt)
                print('    target eigs', np.sort_complex(et))
                print('    mu2 along fibre: max %.2f, time with mu2>0: %.1f of %.1f' % (mu2.max(), (mu2 > 0).sum()*ts[1], ts[-1]))
                res[lab] = (ts, Z, uu, zf)
np.save(_os.path.join(_HERE, 'fibres.npy'), np.array([res['A'][3], res['B'][3]]))
