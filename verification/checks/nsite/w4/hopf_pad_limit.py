"""Padding and (H3): a/b at the bottom-padded paper Example (n = 2 -> 3, X = M1E -> M2E) tends to the n = 2 value
-38747308/1829692085 as eps -> 0 (exact a/b at eps = 10^-2..10^-4; kon = beta0/(2 x_X))."""
import sys, os, json
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hopf_witnesses_lib import rates, dz
from hopf_nd import analyse
from pad import pad
x = dict(M0=Fr(1), M1=Fr(1, 4), M2=Fr(1), E=Fr(2), F=Fr(1), M0E=Fr(4), M1E=Fr(2), M2F=Fr(4), M1F=Fr(1))
phi = [Fr(4), Fr(1, 2)]; out = {}
ref = Fr(-38747308, 1829692085); print('n=2 a/b =', float(ref))
for e in (2, 3, 4):
    eps = Fr(1, 10**e); y, ph = pad(2, x, phi, 'bottom', eps)
    a0, b0 = dz(3, y, ph, 'M2E'); res = analyse(3, y, rates(3, y, ph), 'M2E', a0, b0)
    ab = Fr(res['a_over_b']); res['a_over_b_float'] = float(ab); res['rel_dev'] = float(abs(ab - ref)/abs(ref))
    out[str(eps)] = res; print(eps, res['H1'], res['H2'], res['ab_sign'], float(ab), res['rel_dev'], flush=True)
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'hopf_pad_limit.json'), 'w'), indent=1)
