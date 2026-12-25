"""Numerical periodic orbit of the full 7-dim slow-fast system at a given eps (double precision, NOT validated).
Section: hyperplane through a point on the upper slow arc, normal = flow direction there.
python3 -I orbit_num.py EPS  ->  orbit_EPS.npz (period, section point, dense samples)"""
import sys, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fastsys
from scipy.integrate import solve_ivp
from scipy.optimize import fsolve
EPS = float(sys.argv[1])
def rhs(t, Y):
    f, du = fastsys.full(list(Y[:6]), Y[6], EPS); return np.array(f + [du])
def jac7(Y):
    y, u = list(Y[:6]), Y[6]
    J = np.zeros((7, 7)); J[:6, :6] = np.array(fastsys.jac(y, u), float); J[:6, 6] = np.array(fastsys.dfdu(y, u), float)
    kon, koff, Zt = 1/148, 1/74, 16
    wy = np.zeros(6); wy[3] = kon*(Zt - u); wu = -kon*y[3] - koff
    J[3, :6] -= EPS*wy; J[3, 6] -= EPS*wu; J[6, :6] = EPS*wy; J[6, 6] = EPS*wu
    return J
y0 = np.array([0.25, 1.05, 4, 2, 4, 1, 8.0])
s = solve_ivp(rhs, (0, 30*85/EPS), y0, method='Radau', rtol=1e-11, atol=1e-13, jac=lambda t, Y: jac7(Y))
Y = s.y[:, -1]
# settle and find a section point on the upper arc at u = 7.8 with u increasing
U0 = 7.8
def ev(t, Y): return Y[6] - U0
ev.direction = 1
s2 = solve_ivp(rhs, (0, 3*85/EPS), Y, method='Radau', rtol=1e-12, atol=1e-14, jac=lambda t, Y: jac7(Y), events=ev)
hits = [y for y in s2.y_events[0] if y[1] > 1.0]
x0 = hits[-1]; n0 = rhs(0, x0); n0 = n0/np.linalg.norm(n0)
def ret(z):
    """z: point on section (x0 + B z); return first return to the section after leaving it."""
    B = np.linalg.qr(np.column_stack([n0, np.eye(7)[:, :6]]))[0][:, 1:]
    X = x0 + B @ z
    def evs(t, Y): return n0 @ (Y - x0)
    evs.direction = 1
    ss = solve_ivp(rhs, (0, 3*85/EPS), X, method='Radau', rtol=1e-13, atol=1e-15, jac=lambda t, Y: jac7(Y), events=evs)
    te = [t for t, yy in zip(ss.t_events[0], ss.y_events[0]) if t > 10]
    ye = [yy for t, yy in zip(ss.t_events[0], ss.y_events[0]) if t > 10]
    return B.T @ (ye[0] - x0), te[0]
B = np.linalg.qr(np.column_stack([n0, np.eye(7)[:, :6]]))[0][:, 1:]
z = np.zeros(6)
for it in range(6):
    zr, T = ret(z); print('it', it, 'return residual', np.abs(zr - z).max(), 'period', T, flush=True)
    if np.abs(zr - z).max() < 1e-12: break
    z = zr          # strongly contracting: plain iteration
x0 = x0 + B @ z
ss = solve_ivp(rhs, (0, T), x0, method='Radau', rtol=1e-13, atol=1e-15, jac=lambda t, Y: jac7(Y), dense_output=True)
print('eps', EPS, 'period', T, 'eps*period', EPS*T, 'closure', np.abs(ss.y[:, -1] - x0).max())
# dense resample by arc length (fine)
tt = np.linspace(0, T, 400001); YY = ss.sol(tt)
seg = np.linalg.norm(np.diff(YY, axis=1), axis=0); sl = np.concatenate([[0], np.cumsum(seg)])
sg = np.linspace(0, sl[-1], 200001); tg = np.interp(sg, sl, tt)
# refine: where time steps per arc-length are large, use dense output directly
DATA = os.environ.get('ORBIT_DATA', os.path.join(os.path.dirname(os.path.dirname(HERE)), 'out', 'orbit')); os.makedirs(DATA, exist_ok=True)
np.savez(os.path.join(DATA, 'orbit_%g.npz' % EPS), x0=x0, T=T, t=tg, y=ss.sol(tg), n0=n0)
