"""check `markevich-no-hopf`: exact check of C4 at oscillatory states of A and B: RHP count at w = 0, 1, 1e8 (h_6 -> w*h_6, same free
(M,MAPKK,MKP3), so same steady state except M_MKP3) and sign of det(-J) (char. poly constant term)."""
import sys, os, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from rmodel import ss, Jred, kdict_to_vec
from kpts import kpoint
from exact import classify
res = {}
for tag, fn in [('A', 'cert_pubtotals_026.json'), ('B', 'cert_near_026.json')]:
    ks, x0 = kpoint(fn); c = np.log10([x0[0], x0[3], x0[4]]); df = {a: float(b) for a, b in ks.items()}; k = kdict_to_vec(df)
    rng = np.random.default_rng(5); z = c + rng.uniform(-3, 3, (20000, 3))
    ev = np.linalg.eigvals(Jred(ss(10 ** z[:, 0], 10 ** z[:, 1], 10 ** z[:, 2], df), k)); mag = np.abs(ev)
    rhp = ev.real > 1e-10 * mag; cpx = np.abs(ev.imag) > 1e-8 * mag
    cand = np.where((mag.max(-1) < 1e8) & (rhp.sum(-1) == 2) & ((rhp & cpx).sum(-1) == 2))[0]
    pats = []; 
    for i in cand[:40]:
        M, E, F = (Fr(float(10 ** v)) for v in z[i])
        r1 = classify(M, E, F, ks)
        if not r1.get('osc'): continue
        r0 = classify(M, E, F, dict(ks, h_6='0')); rinf = classify(M, E, F, dict(ks, h_6=str(Fr(ks['h_6']) * 10 ** 8)))
        pats.append((r0['nrhp'], r1['nrhp'], rinf['nrhp'], int(r0['det_negJ'] > 0), int(r1['det_negJ'] > 0)))
        if len(pats) >= 15: break
    res[tag] = pats
    print(tag, 'patterns (nRHP w=0, w=1, w=1e8, det(-J)>0 at w=0, at w=1):', sorted(set(pats)), 'n =', len(pats))
json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'locus.json'), 'w'))
