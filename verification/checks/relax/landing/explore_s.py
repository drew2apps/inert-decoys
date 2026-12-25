import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_STUDY = _os.environ.get('STUDY_DIR', _os.path.join(_HERE, '..', '..', 'studies', 'certified-cycle'))
import sys, json, numpy as np
sys.path.insert(0, _STUDY)
import fastsys
from scipy.integrate import solve_ivp
LE = json.load(open(_os.path.join(_HERE, 'localexit.json'))); BA = json.load(open(_os.path.join(_HERE, 'basins.json')))
for lab, key in [('A', [k for k in LE if k.startswith('A')][0]), ('B', [k for k in LE if k.startswith('B')][0])]:
    d = LE[key]; e = np.array(d['e']); v = np.array(d['v']); w = np.array(d['w']); u = d['u']; sg = d['sgn']; sig = d['sigma']
    bk = 'low target at u_A' if lab == 'A' else 'high target at u_B'
    P = np.array(BA[bk]['P']); ys = np.array(BA[bk]['ystar']); rmax = BA[bk]['rmax']
    y0 = e + sg*sig*v
    rhs = lambda t, y: fastsys.fast(list(y), u)
    def hit(t, y): z = y - ys; return np.sqrt(z @ P @ z) - 0.5*rmax
    hit.terminal = True
    sol = solve_ivp(rhs, (0, 1e5), y0, method='Radau', rtol=1e-12, atol=1e-14, events=hit, dense_output=True)
    ts = np.linspace(0, sol.t[-1], 20000); Y = sol.sol(ts)
    s = w @ (Y - e[:, None]); sd = np.array([w @ np.array(fastsys.fast(list(Y[:, i]), u)) for i in range(len(ts))])
    mono = np.all(sg*sd > 0)
    i_first_bad = np.argmax(sg*sd <= 0) if not mono else None
    print(lab, 'T to basin %.1f' % sol.t[-1], 's monotone all the way:', mono, ' s range %.4f..%.4f' % (s.min(), s.max()),
          ' first nonmonotone at t=%s s=%s' % ((ts[i_first_bad], s[i_first_bad]) if i_first_bad is not None else ('-', '-')))
    # time spent with |s|<0.05 and the speed there
    for thr in (0.02, 0.05, 0.1, 0.3, 1.0):
        idx = np.argmax(sg*s > thr) if np.any(sg*s > thr) else None
        print('   reach s=%.2f at t=%.1f' % (thr, ts[idx]) if idx is not None else '   never s=%.2f' % thr)
    # random disc points
    B = np.array(d['B']); P5 = np.array(d['P5']); L5 = np.linalg.cholesky(np.linalg.inv(P5))
    rng = np.random.default_rng(1); ok = 0; N = 12
    for j in range(N):
        z = rng.normal(size=5); z = L5 @ z; z = z/np.sqrt(z @ P5 @ z)*d['discP']
        yy = y0 + B @ z
        so = solve_ivp(rhs, (0, 1e5), yy, method='Radau', rtol=1e-10, atol=1e-13, events=hit)
        ok += len(so.t_events[0]) > 0
    print('   disc boundary samples landing in target basin: %d/%d' % (ok, N))
