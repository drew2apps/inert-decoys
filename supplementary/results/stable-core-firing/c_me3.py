import sys, numpy as np, clib
net, X, LR = sys.argv[1], sys.argv[2], float(sys.argv[3])
S = clib.setup(net); a = clib.reduce(clib.coeffs(S)); m = len(a) - 1; nv = S['ctx'].nvars(); i = S['sp'].index(X)
Rk, Dk = [], []
for x in a[1:]:
    Ec = np.array(x.monoms(), float).reshape(-1, nv); Cc = np.array([int(c) for c in x.coeffs()], float)
    has = Ec[:, i] > 0; Rk.append((Ec[~has], Cc[~has])); Dk.append((Ec[has], Cc[has]))
W = np.exp(np.linspace(-14, 14, 2000)); lam = 1j * W
rng = np.random.default_rng(7); best = -9; arg_best = None
for ch in range(30):
    L = np.exp(rng.uniform(-LR, LR, size=(300, nv))); L[:, i] = 1; L[:, -1] = 1; lg = np.log(L)
    b = np.array([(np.exp(lg @ E.T) * C).sum(1) for E, C in Rk]).T; d = np.array([(np.exp(lg @ E.T) * C).sum(1) if len(C) else np.zeros(300) for E, C in Dk]).T
    Rw = np.ones((300, len(W)), complex) * lam ** m; Dw = np.zeros((300, len(W)), complex)
    for k in range(1, m + 1):
        Rw += b[:, k - 1:k] * lam ** (m - k); Dw += d[:, k - 1:k] * lam ** (m - k)
    ang = np.angle(Dw / Rw)
    mx = ang.max()
    if mx > best:
        best = mx; s, j = np.unravel_index(ang.argmax(), ang.shape); arg_best = (L[s].round(4).tolist(), W[j])
print(net, X, 'max arg zeta / pi =', best / np.pi, ' at w =', arg_best[1])
names = S['hn'] + S['cn']
print(dict(zip(names, [round(np.log2(v), 1) for v in arg_best[0][:-1]])))
