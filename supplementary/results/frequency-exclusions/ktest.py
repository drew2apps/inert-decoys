"""Numeric test of a sufficient condition for G > 0 at B-folds (X = M, NINE):
G = b5 a5* - b6 a4* and the clamped fold certificate gives b6 <= (hE + hME) c1 b5, so
G >= b5 (a5* - (hE + hME) c1 a4*) when b5 > 0. Is K := a5* - (hE + hME) c1 a4* > 0 at B-folds?"""
import numpy as np, plib
Nm = plib.Num('NINE', 'M'); m = Nm.m; nv = Nm.nv; i = Nm.i; names = Nm.names
rng = np.random.default_rng(2); vals = []
for ch in range(20):
    lg = rng.uniform(-5, 5, size=(5000, nv)); lg[:, i] = 0; lg[:, -1] = 0
    b, d = Nm.coeffs(lg); ok = (b[:, m] > 0) & (d[:, m] < 0)
    t = -b[ok, m] / d[ok, m]; a = b[ok] + t[:, None] * d[ok]
    L = (np.exp(lg[ok, names.index('hE')]) + np.exp(lg[ok, names.index('hME')])) * np.exp(lg[ok, names.index('c1')])
    K = (a[:, m - 1] - L * a[:, m - 2]) / (a[:, m - 1] + L * a[:, m - 2]); vals.append(K)
K = np.concatenate(vals); print('B folds', len(K), 'min normalised K', K.min(), 'frac K<0', (K < 0).mean())
