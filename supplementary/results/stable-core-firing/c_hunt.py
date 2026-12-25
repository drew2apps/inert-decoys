"""Dump candidate counterexamples to D' (root-locus form), chunked to save memory."""
import sys, json, numpy as np, clib
net, X, NS, seed, lo, hi = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6])
S = clib.setup(net); a = clib.reduce(clib.coeffs(S)); m = len(a) - 1
nv = S['ctx'].nvars(); i = S['sp'].index(X)
Rk, Dk = [], []
for x in a[1:]:
    Ec = np.array(x.monoms(), float).reshape(-1, nv); Cc = np.array([int(c) for c in x.coeffs()], float)
    has = Ec[:, i] > 0
    Rk.append((Ec[~has], Cc[~has])); Dk.append((Ec[has], Cc[has]))
W = np.exp(np.linspace(-10, 10, 3000)); lam = 1j * W
rng = np.random.default_rng(seed)
found = []; nq2 = 0
for chunk in range(NS // 500):
    L = np.exp(rng.uniform(lo, hi, size=(500, nv))); L[:, i] = 1.0; L[:, -1] = 1.0
    lg = np.log(L)
    ev = lambda E, C: (np.exp(lg @ E.T) * C).sum(1) if len(C) else np.zeros(500)
    b = np.array([ev(*r) for r in Rk]).T; d = np.array([ev(*r) for r in Dk]).T
    Rw = np.ones((500, len(W)), complex) * lam ** m; Dw = np.zeros((500, len(W)), complex)
    for k in range(1, m + 1):
        Rw += b[:, k - 1:k] * lam ** (m - k); Dw += d[:, k - 1:k] * lam ** (m - k)
    z = Dw / Rw
    q2 = (z.real < 0) & (z.imag > 0)
    nq2 += q2.any(1).sum()
    z0 = d[:, -1] / b[:, -1]
    for s in np.nonzero(q2.any(1))[0]:
        ok = b[s, -1] > 0 and d[s, -1] < 0
        j = np.argmin(np.where(q2[s], z[s].real, np.inf))
        if (not ok) or z[s, j].real < z0[s] * (1 + 1e-9):
            found.append(dict(L=L[s].tolist(), w=float(W[j]), zeta=[float(z[s, j].real), float(z[s, j].imag)], z0=float(z0[s]), b6=float(b[s, -1]), d6=float(d[s, -1]),
                              absR=float(abs(Rw[s, j])), minabsR=float(np.abs(Rw[s]).min())))
print(net, X, 'states', NS, 'Q2', int(nq2), 'candidates', len(found))
json.dump(found, open(f'cand_{net}_{X}_{seed}.json', 'w'), indent=1)
for f in found[:8]:
    print(f['w'], f['zeta'], f['z0'], 'b6', f['b6'], 'd6', f['d6'], '|R|', f['absR'], 'min|R|', f['minabsR'])
