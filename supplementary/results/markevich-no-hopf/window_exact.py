"""check `markevich-no-hopf`: Kd(M-MKP3) window at E2 points A, B with EXACT classification (exact.py) of float-screened candidates.
For each rebinding scale w (h_6 -> w*h_6, off-rate h6 fixed): 20k log-uniform free (M,MAPKK,MKP3) within +-3.5 decades
of the certified state; float eigenvalues rank candidates by g = max Re/|lambda| over complex eigenvalues; the top 40
plus 60 random states are classified exactly. osc_exact = number of exactly-confirmed unstable foci (2 RHP, complex)."""
import sys, os, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from rmodel import ss, Jred, kdict_to_vec
from kpts import kpoint
from exact import classify
NS = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
out = {}
for tag, fn in [('A', 'cert_pubtotals_026.json'), ('B', 'cert_near_026.json')]:
    ks, x0 = kpoint(fn); c = np.log10([x0[0], x0[3], x0[4]]); rows = []
    for lw in np.arange(-2.0, 2.01, 0.25):
        d = dict(ks); d['h_6'] = str(Fr(ks['h_6']) * Fr(float(10 ** lw)).limit_denominator(10 ** 9))
        df = {a: float(Fr(b)) for a, b in d.items()}; k = kdict_to_vec(df)
        rng = np.random.default_rng(int(1000 + 100 * lw)); z = c + rng.uniform(-3.5, 3.5, (NS, 3))
        x = ss(10 ** z[:, 0], 10 ** z[:, 1], 10 ** z[:, 2], df); ev = np.linalg.eigvals(Jred(x, k))
        mag = np.maximum(np.abs(ev), 1e-300); cpx = np.abs(ev.imag) > 1e-8 * mag
        g = np.where(cpx, ev.real / mag, -np.inf).max(-1)
        stiff = np.abs(ev).max(-1) > 1e8          # float eigenvalues untrustworthy there (see NOTES.md)
        rhp = ev.real > 1e-10 * mag; fosc = (~stiff) & (rhp.sum(-1) == 2) & ((rhp & cpx).sum(-1) == 2)
        gs = np.where(stiff, -np.inf, g)
        cand = [i for i in np.argsort(-gs)[:40] if np.isfinite(gs[i])]
        fo = np.where(fosc)[0]; cand += list(rng.choice(fo, min(30, fo.size), replace=False))
        cand += list(rng.choice(np.where(stiff)[0], min(30, int(stiff.sum())), replace=False))
        pick = list(dict.fromkeys(int(i) for i in cand))
        n_exact = 0; n_st = 0; n_float = int(fosc.sum())
        for i in pick:
            M, E, F = (Fr(float(10 ** v)) for v in z[i])
            r = classify(M, E, F, d)
            if r.get('osc'): n_exact += 1; n_st += int(stiff[i])
        Kd = float(Fr(d['h6']) / Fr(d['h_6']))
        rows.append(dict(log10w=float(lw), Kd=Kd, checked=len(pick), osc_exact=n_exact, osc_exact_stiff=n_st, float_osc_nonstiff=n_float))
        print(tag, 'log10 w %+.2f Kd %.4g nM: exact osc %d/%d checked (%d stiff); float osc (non-stiff) %d/%d'
              % (lw, Kd, n_exact, len(pick), n_st, n_float, NS), flush=True)
    out[tag] = rows
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'window_exact.json'), 'w'), indent=1)
