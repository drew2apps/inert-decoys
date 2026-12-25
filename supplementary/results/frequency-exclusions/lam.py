"""Edge lines d6 = 0 < b6 (all states stable): there zeta(0) = 0, K1(0) = d5 b6 > 0, and Re zeta = (Lam/b6^2) u + ...
with Lam = b5 d5 - b6 d4. Lam < 0 anywhere would give stable-state firing for X (counterexample).
Numeric (computed): put d6 = 0 by solving for a variable v in which d6 = alpha + v beta (beta, alpha of opposite sign)."""
import sys, numpy as np, plib
net, X, v, LR, NS = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), int(sys.argv[5])
S, a, b, d, m, i = plib.bd(net, X); Nm = plib.Num(net, X); nv = Nm.nv; names = Nm.names
iv = names.index(v)
d6 = d[m]; beta = d6.derivative(iv); alpha = d6 - S['ctx'].gens()[iv] * beta
def comp(f): return np.array(f.monoms(), float).reshape(-1, nv), np.array([int(c) for c in f.coeffs()], float)
A_, B_ = comp(alpha), comp(beta)
print('beta coeff signs', (B_[1] > 0).sum(), (B_[1] < 0).sum(), 'alpha', (A_[1] > 0).sum(), (A_[1] < 0).sum())
rng = np.random.default_rng(3); worst = (9, None); n = 0
for ch in range(0, NS, 2000):
    lg = rng.uniform(-LR, LR, size=(2000, nv)); lg[:, i] = 0; lg[:, -1] = 0; lg[:, iv] = 0
    al = Nm.ev(lg, A_); be = Nm.ev(lg, B_)
    ok = (al * be < 0); lg = lg[ok]; lg[:, iv] = np.log(-al[ok] / be[ok])
    bb, dd = Nm.coeffs(lg)
    sel = (bb[:, m] > 0) if __import__("os").environ.get("ALLB") != "1" else (bb[:, m] == bb[:, m]); bb, dd, lg = bb[sel], dd[sel], lg[sel]; n += len(bb)
    Lam = bb[:, m-1] * dd[:, m-1] - bb[:, m] * dd[:, m-2]
    nrm = Lam / (np.abs(bb[:, m-1] * dd[:, m-1]) + np.abs(bb[:, m] * dd[:, m-2]))
    k = np.argmin(nrm)
    if len(nrm) and nrm[k] < worst[0]: worst = (float(nrm[k]), lg[k], float(np.abs(dd[k, m]) / np.abs(dd[k, m-1])))
print(net, X, 'edge points', n, 'min normalised Lam', worst[0], '|d6|/|d5| there', worst[2])
print({names[k]: round(float(worst[1][k]), 2) for k in range(nv - 1)})
