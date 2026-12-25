"""Numeric exploration: F(iw) = R/P (= 1/w). Fire <=> F in open 3rd quadrant. Classify states by sign(a6), sign(b6)."""
import sys, numpy as np, clib
net = sys.argv[1]; NS = int(sys.argv[2]); seed = int(sys.argv[3])
S = clib.setup(net); a = clib.reduce(clib.coeffs(S)); m = len(a) - 1
nv = S['ctx'].nvars()
def comp(f):
    E = np.array(f.monoms(), dtype=float).reshape(-1, nv); Cc = np.array([int(c) for c in f.coeffs()], float); return E, Cc
A = [comp(x) for x in a[1:]]
rng = np.random.default_rng(seed)
n = S['n']; nc = len(S['C'])
L = np.exp(rng.uniform(-4, 4, size=(NS, nv)))   # h, c, (u unused)
L[:, -1] = 1.0
def ev(E, Cc, X):
    return (np.exp(np.log(X) @ E.T) * Cc).sum(1)
W = np.exp(np.linspace(-8, 8, 3000))
out = {}
for X in S['sp']:
    i = S['sp'].index(X)
    X0 = L.copy(); X0[:, i] = 1e-300
    av = np.array([ev(E, Cc, L) for E, Cc in A]).T
    bv = np.array([ev(E, Cc, X0) for E, Cc in A]).T
    # polys l^6 + a1 l^5 ...
    lam = 1j * W
    Pw = np.ones((NS, len(W)), complex) * lam ** m
    Rw = Pw.copy()
    for k in range(1, m + 1):
        Pw += av[:, k - 1:k] * lam ** (m - k); Rw += bv[:, k - 1:k] * lam ** (m - k)
    F = Rw / Pw
    fire = ((F.real < 0) & (F.imag < 0)).any(1)
    s6 = np.sign(av[:, -1]); r6 = np.sign(bv[:, -1])
    reneg = (F.real < 0).any(1); imneg_when_reneg = ((F.real < 0) & (F.imag < 0)).any(1)
    for key, msk in [('a6>0,b6>0', (s6 > 0) & (r6 > 0)), ('a6>0,b6<0', (s6 > 0) & (r6 < 0)), ('a6<0,b6<0', (s6 < 0) & (r6 < 0)), ('a6<0,b6>0', (s6 < 0) & (r6 > 0))]:
        out.setdefault(key, []).append((X, int(msk.sum()), int(fire[msk].sum()), int(reneg[msk].sum()), float(F.real[msk].min()) if msk.any() else None))
for k, v in out.items():
    print(k)
    for row in v: print('   ', row)
