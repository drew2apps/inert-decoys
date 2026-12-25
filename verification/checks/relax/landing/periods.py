"""eps*period vs eps (double precision LSODA, not validated), to check eps*T -> T0 ~ 82.518 with ~eps^(2/3)."""
import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_STUDY = _os.environ.get('STUDY_DIR', _os.path.join(_HERE, '..', '..', 'studies', 'certified-cycle'))

import sys, numpy as np, time
sys.path.insert(0, _STUDY)
import fastsys
from scipy.integrate import solve_ivp
for EPS in [float(a) for a in sys.argv[1:]]:
    t0 = time.time()
    rhs = lambda t, Y: (lambda fd: fd[0] + [fd[1]])(fastsys.full(list(Y[:6]), Y[6], EPS))
    y0 = [0.25, 1.05, 4, 2, 4, 1, 8.0]
    ev = lambda t, Y: Y[1] - 1.0; ev.direction = 1
    s = solve_ivp(rhs, (0, 5*90/EPS), y0, method='LSODA', rtol=1e-10, atol=1e-12, events=ev)
    tc = s.t_events[0]
    P = np.diff(tc)
    print('eps', EPS, 'eps*periods', np.round(P*EPS, 5), 'last', P[-1]*EPS, 'eps^(2/3)', EPS**(2/3), 'runtime %.0fs' % (time.time()-t0), flush=True)
