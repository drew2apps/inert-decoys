"""Independent simulation check of the two design points, on my own extended model.
Family: s = z/z0 at fixed core state (the same exactly-rational family the Hopf bracket uses).
Usage: python3 -I sim_mine.py X key mode   with mode = sqrt | hyst"""
import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
import sys; sys.path.insert(0, __file__.rpartition("/")[0] or ".")
import json, numpy as np, fast as Fm
from scipy.integrate import solve_ivp

D = _os.path.join(_HERE, '..', '..', 'studies', 'realistic-decoys') + '/'


def setup(X, key, s):
    r = json.load(open(D + 'frontier.json'))[X][key]
    kon = r['kon_per_M_s'] / 1e9; koff = r['koff']
    x = Fm.ss(*r['free']); xX = x[Fm.IX[X]]
    z = s * r['alpha'] / kon; XZ = kon * xX * z / koff
    sp2, Nm, Ya, kv = Fm.ext(X, kon, koff)
    xe = np.concatenate([x, [z, XZ]])
    return r, sp2, Nm, Ya, kv, xe


def run(Nm, Ya, kv, y0, T, per, ipp):
    f = lambda t, y: Fm.rhs(np.maximum(y, 0), Nm, Ya, kv)
    sol = solve_ivp(f, (0, T), y0, method='LSODA', rtol=1e-10, atol=1e-10, dense_output=True)
    tt = np.linspace(T - 12 * per, T, 6000)
    y = sol.sol(tt)
    v = y[ipp]
    amp = float(v.max() - v.min())
    c = v - v.mean()
    zc = tt[1:][(c[:-1] < 0) & (c[1:] >= 0)]
    P = float(np.mean(np.diff(zc))) / 60 if len(zc) > 2 else None
    return y[:, -1], amp, P, float(v.mean())


if __name__ == '__main__':
    X, key, mode = sys.argv[1:4]
    out = []
    if mode == 'sqrt':
        amps = []
        for d in (0.0025, 0.005, 0.01):
            s = 1 - d
            r, sp2, Nm, Ya, kv, xe = setup(X, key, s)
            per = 2 * np.pi / r['w']; ipp = sp2.index('Mpp')
            y0 = xe * (1 + 0.02 * np.cos(np.arange(len(xe))))
            _, amp, P, mean = run(Nm, Ya, kv, y0, 400 * per, per, ipp)
            amps.append(amp)
            print(f'  s=1-{d}: Mpp amplitude {amp:.4g} nM, period {P if P is None else round(P,2)} min, mean {mean:.4g} nM', flush=True)
            out.append(dict(s=s, amp=amp, period_min=P, mean=mean))
        print('  amplitude ratios a(2d)/a(d):', [round(amps[i + 1] / amps[i], 4) for i in range(len(amps) - 1)], '(sqrt2 = 1.4142)')
    else:
        # start from a large perturbation on the linearly stable side: does a big cycle persist?
        for s in (1.02, 1.01, 1.0, 0.99):
            r, sp2, Nm, Ya, kv, xe = setup(X, key, s)
            per = 2 * np.pi / r['w']; ipp = sp2.index('Mpp')
            y0 = xe.copy(); y0[ipp] *= 3.0; y0[Fm.IX['M']] = max(y0[Fm.IX['M']] * 0.3, 1e-3)
            _, amp, P, mean = run(Nm, Ya, kv, y0, 300 * per, per, ipp)
            print(f'  s={s}: from large start -> Mpp amplitude {amp:.4g} nM, period {P if P is None else round(P,2)} min', flush=True)
            out.append(dict(s=s, amp=amp, period_min=P, mean=mean, start='large'))
            _, amp2, P2, _ = run(Nm, Ya, kv, xe * (1 + 1e-4 * np.cos(np.arange(len(xe)))), 300 * per, per, ipp)
            print(f'        from small start -> Mpp amplitude {amp2:.4g} nM, period {P2 if P2 is None else round(P2,2)} min', flush=True)
            out.append(dict(s=s, amp=amp2, period_min=P2, start='small'))
    json.dump(out, open(f'sim_mine_{X}_{key}_{mode}.json', 'w'), indent=1)
