"""Sanity check of Theorems P1/P2 (computed): at random states, Phi = P/R (stable states, every X) and zeta = D/R
(X = ME, MppF, every state) are outside the open second quadrant at w = 1e-4 * s and w = 1e4 * s (s = b1)."""
import numpy as np, plib
for net in ['NINE', 'NINE_R']:
    for X in ['M', 'Mp', 'Mpp', 'E', 'F', 'ME', 'MpE', 'MppF', 'MpF']:
        Nm = plib.Num(net, X); m = Nm.m; nv = Nm.nv; i = Nm.i; rng = np.random.default_rng(1)
        lg = rng.uniform(-4, 4, size=(3000, nv)); lg[:, -1] = 0
        b, d = Nm.coeffs(np.where(np.arange(nv) == i, 0, lg)); hX = np.exp(lg[:, i])
        a = b + hX[:, None] * d; bad = 0; nst = 0; badz = 0
        for s in range(3000):
            st = np.all(np.roots(a[s]).real < -1e-12 * abs(a[s, 1]))
            for w in (1e-4 * abs(b[s, 1]), 1e4 * abs(b[s, 1])):
                l = 1j * w; R = np.polyval(b[s], l)
                if st:
                    Phi = np.polyval(a[s], l) / R; bad += int(Phi.real < 0 and Phi.imag > 0)
                if X in ('ME', 'MppF'):
                    dz = d[s].copy(); dz[0] = 0; z = np.polyval(dz, l) / R; badz += int(z.real < 0 and z.imag > 0)
            nst += int(st)
        print(net, X, 'stable states', nst, 'P1 violations', bad, ' P2 violations', badz if X in ('ME', 'MppF') else '-')
