"""check `markevich-no-hopf`: independent simulation at point A: pick an exactly-confirmed unstable focus, perturb within its class,
integrate (BDF, own rhs/Jacobian) for 3000 s with the fitted rebinding and with h_6 = 0 (same initial state, same
totals); report Mpp amplitude over successive windows and totals drift."""
import sys, os, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from scipy.integrate import solve_ivp
from rmodel import ss, Jred, J, f, kdict_to_vec, totals, N
from kpts import kpoint
from exact import classify
TEND = int(sys.argv[1]) if len(sys.argv) > 1 else 3000
ks, x0 = kpoint('cert_pubtotals_026.json'); df = {a: float(b) for a, b in ks.items()}; k = kdict_to_vec(df)
c = np.log10([x0[0], x0[3], x0[4]]); rng = np.random.default_rng(11); z = c + rng.uniform(-3, 3, (40000, 3))
X = ss(10 ** z[:, 0], 10 ** z[:, 1], 10 ** z[:, 2], df); ev = np.linalg.eigvals(Jred(X, k)); mag = np.abs(ev)
rhp = ev.real > 1e-10 * mag; cpx = np.abs(ev.imag) > 1e-8 * mag
cand = np.where((mag.max(-1) < 1e8) & (rhp.sum(-1) == 2) & ((rhp & cpx).sum(-1) == 2))[0]
dist = np.abs(np.log10(totals(X[cand]) / [500, 50, 100])).max(-1); order = cand[np.argsort(dist)]
for i in order:
    if classify(*(Fr(float(10 ** v)) for v in z[i]), ks).get('osc'): break
xs = X[i]; T = totals(xs); lam = ev[i][np.argmax(ev[i].real)]
print('state totals (ERK, MEK, MKP3) nM', T.round(1), 'leading eig', lam, 'period %.2f s' % (2 * np.pi / abs(lam.imag)))
U, S, Vt = np.linalg.svd(N); B = U[:, :8]
d = B @ (B.T @ (0.01 * xs * rng.standard_normal(11))); xi = xs + d; assert xi.min() > 0
out = dict(totals=T.tolist(), lam=[lam.real, lam.imag])
for name, kk in [('fitted', k), ('h_6=0', np.where(np.arange(len(k)) == 15, 0.0, k))]:
    s = solve_ivp(lambda t, y: f(y, kk), (0, TEND), xi, method='BDF', jac=lambda t, y: J(y, kk), rtol=1e-9, atol=1e-12,
                  t_eval=np.linspace(0, TEND, int(TEND * 10) + 1))
    mpp = s.y[2]; amp = [float(np.ptp(mpp[(s.t >= a) & (s.t < a + TEND // 10)])) for a in range(0, TEND, TEND // 10)]
    drift = float(np.abs(totals(s.y[:, -1]) - T).max())
    out[name] = dict(amp_per_tenth=amp, final_Mpp=float(mpp[-1]), totals_drift=drift, status=int(s.status))
    print(name, 'Mpp peak-to-peak per TEND/10 window', np.round(amp, 4), 'totals drift %.2e' % drift)
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'simcheck_%d.json' % TEND), 'w'))
