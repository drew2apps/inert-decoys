"""Root-locus hunt over all species: classify Q2 states. Counts:
 Q2 : zeta(iw) in Q2 for some w (=> fire for h_X large enough)
 stableF : fire possible at a STABLE core state (Hopf h_X below fold, or no fold) -> counterexample to D'
 b6neg : Q2 with b6<0 (clamped network unstable) -> would violate earlier."""
import sys, json, numpy as np, clib
net, NS, seed, lo, hi = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
S = clib.setup(net); a = clib.reduce(clib.coeffs(S)); m = len(a) - 1
nv = S['ctx'].nvars()
W = np.exp(np.linspace(-10, 10, 2500)); lam = 1j * W
rng = np.random.default_rng(seed)
summary = {}
for X in (sys.argv[6].split(',') if len(sys.argv) > 6 else S['sp']):
    i = S['sp'].index(X)
    Rk, Dk = [], []
    for x in a[1:]:
        Ec = np.array(x.monoms(), float).reshape(-1, nv); Cc = np.array([int(c) for c in x.coeffs()], float)
        has = Ec[:, i] > 0
        Rk.append((Ec[~has], Cc[~has])); Dk.append((Ec[has], Cc[has]))
    cnt = dict(Q2=0, stableF=0, b6neg=0, d6pos=0); ex = []; bneg = []
    for chunk in range(NS // 400):
        L = np.exp(rng.uniform(lo, hi, size=(400, nv))); L[:, i] = 1.0; L[:, -1] = 1.0
        lg = np.log(L)
        ev = lambda E, C: (np.exp(lg @ E.T) * C).sum(1) if len(C) else np.zeros(400)
        b = np.array([ev(*r) for r in Rk]).T; d = np.array([ev(*r) for r in Dk]).T
        Rw = np.ones((400, len(W)), complex) * lam ** m; Dw = np.zeros((400, len(W)), complex)
        for k in range(1, m + 1):
            Rw += b[:, k - 1:k] * lam ** (m - k); Dw += d[:, k - 1:k] * lam ** (m - k)
        z = Dw / Rw
        q2 = (z.real < 0) & (z.imag > 0)
        z0 = d[:, -1] / b[:, -1]
        for s in np.nonzero(q2.any(1))[0]:
            cnt['Q2'] += 1
            j = np.argmin(np.where(q2[s], z[s].real, np.inf))
            if b[s, -1] < 0:
                cnt['b6neg'] += 1
                bneg.append(dict(L=L[s].tolist(), w=float(W[j]), zeta=[float(z[s, j].real), float(z[s, j].imag)], z0=float(z0[s]), b6=float(b[s, -1]), d6=float(d[s, -1]), minabsR=float(np.abs(Rw[s]).min()), absR=float(abs(Rw[s, j]))))
            if b[s, -1] > 0 and d[s, -1] >= 0: cnt['d6pos'] += 1
            if b[s, -1] > 0 and (d[s, -1] >= 0 or z[s, j].real < z0[s] * (1 + 1e-6)):
                cnt['stableF'] += 1
                ex.append(dict(L=L[s].tolist(), w=float(W[j]), zeta=[float(z[s, j].real), float(z[s, j].imag)], z0=float(z0[s]), b6=float(b[s, -1]), d6=float(d[s, -1])))
    summary[X] = cnt
    json.dump(ex, open(f'cand_{net}_{X}_{seed}.json', 'w')); json.dump(bneg, open(f'bneg_{net}_{X}_{seed}.json', 'w'))
    print(net, X, cnt, flush=True)
json.dump(summary, open(f'hunt_{net}_{seed}.json', 'w'), indent=1)
