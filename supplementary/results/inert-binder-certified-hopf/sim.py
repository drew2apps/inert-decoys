"""earlier X: simulate the mass-action ODE at segment parameter t (from a hopf_*.json) starting from the steady state
plus a small perturbation within its class; report late-time oscillation amplitude (relative)."""
import sys, json, numpy as np
from fractions import Fraction as Fr
from scipy.integrate import solve_ivp
d = json.load(open(sys.argv[1])); t = float(sys.argv[2]); eps = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-3
sp = d['species']; rx = d['reactions']; R = np.array(d['rays'], float)
f = lambda L: np.array([float(Fr(s)) for s in L])
x = (1-t)*f(d['x1']) + t*f(d['x2']); c = (1-t)*f(d['c1']) + t*f(d['c2']); v = R @ c
idx = {s: i for i, s in enumerate(sp)}
Yr = [[(idx[a], m) for a, m in r[0]] for r in rx]; Yp = [[(idx[a], m) for a, m in r[1]] for r in rx]
k = np.array([v[j]/np.prod([x[i]**m for i, m in Yr[j]]) for j in range(len(rx))])
N = np.zeros((len(sp), len(rx)))
for j in range(len(rx)):
    for i, m in Yr[j]: N[i, j] -= m
    for i, m in Yp[j]: N[i, j] += m
Yr_mat = np.zeros((len(sp), len(rx)))
for j in range(len(rx)):
    for i, m in Yr[j]: Yr_mat[i, j] = m
def rhs(_, z):
    z = np.maximum(z, 1e-300); return N @ (k*np.exp(Yr_mat.T @ np.log(z)))
J = np.array([[sum(N[i, j]*v[j]*m/x[l] for j in range(len(rx)) for (ll, m) in Yr[j] if ll == l) for l in range(len(sp))] for i in range(len(sp))])
ev = np.linalg.eigvals(J); ev = ev[np.abs(ev) > 1e-9*abs(ev).max()]
top = ev[np.argmax(ev.real)]; T = 2*np.pi/abs(top.imag) if abs(top.imag) > 0 else 1.0
# perturb along N (stays in class)
w, V = np.linalg.eig(J); vec = np.real(V[:, np.argmax(w.real)]); z0 = x + eps*x.min()*vec/np.abs(vec).max()
z0 = np.maximum(z0, 1e-300)
Tend = T*float(sys.argv[4]) if len(sys.argv) > 4 else T*400
sol = solve_ivp(rhs, (0, Tend), z0, method='LSODA', rtol=1e-10, atol=1e-14*x.min(), dense_output=True)
ts = np.linspace(0.9*Tend, Tend, 4000); Z = sol.sol(ts)
amp = (Z.max(1)-Z.min(1))/x; i = int(np.argmax(amp))
zf = Z[:, -1]; dist = np.abs(zf - x).max()/x.max()
print(d['net'], f't={t} top eig {top:.4g} period~{T:.4g} late rel.amp max {amp.max():.3g} ({sp[i]}) final |z-x|/max x {dist:.3g} status {sol.status}')
