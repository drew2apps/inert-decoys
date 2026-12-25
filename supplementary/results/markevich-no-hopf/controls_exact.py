"""check `markevich-no-hopf`: single-deletion controls at A and B: float screen (60k states, +-3.5 decades, non-stiff only) + exact
confirmation of every float candidate (up to 60) and 30 stiff states. Reports exactly-confirmed unstable foci."""
import sys, os, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from rmodel import ss, Jred, kdict_to_vec
from kpts import kpoint
from exact import classify
res = {}
for tag, fn in [('A', 'cert_pubtotals_026.json'), ('B', 'cert_near_026.json')]:
    ks, x0 = kpoint(fn); c = np.log10([x0[0], x0[3], x0[4]])
    for nm in ['none', 'h_6', 'k_1', 'k_3', 'h_1', 'h_3', 'h_4']:
        d = dict(ks) if nm == 'none' else dict(ks, **{nm: '0'})
        df = {a: float(Fr(b)) for a, b in d.items()}; k = kdict_to_vec(df)
        rng = np.random.default_rng(99); z = c + rng.uniform(-3.5, 3.5, (60000, 3))
        ev = np.linalg.eigvals(Jred(ss(10 ** z[:, 0], 10 ** z[:, 1], 10 ** z[:, 2], df), k)); mag = np.abs(ev)
        stiff = mag.max(-1) > 1e8; rhp = ev.real > 1e-10 * mag; cpx = np.abs(ev.imag) > 1e-8 * mag
        fosc = (rhp.sum(-1) == 2) & ((rhp & cpx).sum(-1) == 2)
        cand = list(np.where(fosc & ~stiff)[0][:60]) + list(np.where(fosc & stiff)[0][:30])
        pats = [classify(*(Fr(float(10 ** v)) for v in z[i]), d) for i in cand]
        nex = sum(1 for p in pats if p.get('osc'))
        res[tag + ':' + nm] = dict(float_osc_nonstiff=int((fosc & ~stiff).sum()), float_osc_stiff=int((fosc & stiff).sum()),
                                   checked=len(cand), exact_osc=nex, exact_nrhp=sorted({p.get('nrhp') for p in pats}, key=str))
        print(tag, nm + '=0' if nm != 'none' else 'fitted', res[tag + ':' + nm], flush=True)
json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'controls_exact.json'), 'w'), indent=1)
