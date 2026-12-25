"""Root-locus form. p_t = R + t D, t = h_X (R = p|_{h_X=0}, D = dp/dh_X, both free of h_X).
Fire for some h_X <=> zeta(iw) = D(iw)/R(iw) in open Q2; then Hopf at h_X = -1/Re zeta.
Converse D' <=> [zeta(iw) in Q2] => b6 > 0, d6 < 0 and Re zeta(iw) >= zeta(0) = d6/b6.
This tests D' for ALL h_X at once (h_X eliminated)."""
import sys, numpy as np, clib
net = sys.argv[1]; NS = int(sys.argv[2]); seed = int(sys.argv[3]); lo, hi = float(sys.argv[4]), float(sys.argv[5])
S = clib.setup(net); a = clib.reduce(clib.coeffs(S)); m = len(a) - 1
nv = S['ctx'].nvars()
rng = np.random.default_rng(seed)
W = np.exp(np.linspace(-10, 10, 4000)); lam = 1j * W
tot = {}
for X in S['sp']:
    i = S['sp'].index(X)
    Rk, Dk = [], []
    for x in a[1:]:
        Ec = np.array(x.monoms(), float).reshape(-1, nv); Cc = np.array([int(c) for c in x.coeffs()], float)
        has = Ec[:, i] > 0
        Rk.append((Ec[~has], Cc[~has])); Dk.append((Ec[has], Cc[has]))
    L = np.exp(rng.uniform(lo, hi, size=(NS, nv))); L[:, i] = 1.0; L[:, -1] = 1.0
    lg = np.log(L)
    ev = lambda E, C: (np.exp(lg @ E.T) * C).sum(1) if len(C) else np.zeros(NS)
    b = np.array([ev(*r) for r in Rk]).T; d = np.array([ev(*r) for r in Dk]).T
    Rw = np.ones((NS, len(W)), complex) * lam ** m; Dw = np.zeros((NS, len(W)), complex)
    for k in range(1, m + 1):
        Rw += b[:, k - 1:k] * lam ** (m - k); Dw += d[:, k - 1:k] * lam ** (m - k)
    z = Dw / Rw
    q2 = (z.real < 0) & (z.imag > 0)
    anyq2 = q2.any(1)
    z0 = d[:, -1] / b[:, -1]
    ok_sign = (b[:, -1] > 0) & (d[:, -1] < 0)
    leftmost = np.where(q2, z.real, np.inf).min(1)
    viol_sign = anyq2 & ~ok_sign
    viol_left = anyq2 & ok_sign & (leftmost < z0 * (1 + 1e-9))
    marg = np.where(anyq2 & ok_sign, (leftmost - z0) / np.abs(z0), np.nan)
    negreal = ((np.abs(z.imag) < 1e-12 * np.abs(z)) & (z.real < 0)).any(1)
    print(f"{X:5s} states {NS}  Q2 {anyq2.sum():5d}  sign-ok {int((anyq2&ok_sign).sum()):5d}  VIOL_sign {viol_sign.sum()}  VIOL_left {viol_left.sum()}  "
          f"min margin {np.nanmin(marg) if np.isfinite(marg).any() else None}  b6<0:{(b[:,-1]<0).sum()} d6>0:{(d[:,-1]>0).sum()}")
