"""check `sign-lemmas-and-witnesses` H4: at survey points where sign(ab) changes inside the kon interval, exact l1 on the nearby Hopf curve at two
realisations on either side of the crossing (same core state, same alpha, beta, same w)."""
import sys, os, json, math
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_bt import *
SP = ["M", "Mp", "Mpp", "E", "F", "ME", "MpE", "MppF", "MpF"]
RX = [("M+E", "ME"), ("ME", "Mp+E"), ("Mp+E", "MpE"), ("MpE", "Mpp+E"), ("Mpp+F", "MppF"), ("MppF", "Mp+F"), ("Mp+F", "MpF"), ("MpF", "M+F")]
REV = [("ME", "M+E"), ("MpE", "Mp+E"), ("MppF", "Mpp+F"), ("MpF", "Mp+F")]
CYC = {"NINE": [[0, 1, 6, 7], [2, 3, 4, 5]]}; CYC["NINE_R"] = CYC["NINE"] + [[0, 8], [2, 9], [4, 10], [6, 11]]
B = "../../results/sign-lemmas-and-witnesses/bt/"
W_EXP = [int(a) for a in sys.argv[1:]] or [4, 5]
ONLY = None
recs = json.load(open(B + 'bt_survey_NINE_1.json')) + json.load(open(B + 'bt_survey_NINE_R_2.json'))
H = json.load(open('h4_survey.json'))
for rec, h in zip(recs, H):
    if not h['crossings']: continue
    net = rec['net']; rx = RX + (REV if net == 'NINE_R' else []); X = rec['X']
    x = [Fr(t) for t in rec['x']]; c = [Fr(t) for t in rec['c']]; v = [Fr(0)] * len(rx)
    for cj, mode in zip(c, CYC[net]):
        for r in mode: v[r] += cj
    N, Y = stoich(SP, rx); k = [v[j] / math.prod([x[s] ** Y[s][j] for s in range(9)]) for j in range(len(rx))]
    cr = sorted(Fr(t) for t in h['crossings']); probes = [cr[0] / 2, (cr[0] + (cr[1] if len(cr) > 1 else 1)) / 2]
    for w in [Fr(1, 10 ** e) for e in W_EXP]:
        hh = hopf_ab(SP, rx, k, x, X, w)
        if hh is None: continue
        al, be = hh; km = be / x[SP.index(X)]; res = []
        for t in probes:
            l1 = l1_exact(System(*extend(SP, rx, k, x, X, al, be, km * t)), w)
            aa, bb = bt(System(*extend(SP, rx, k, x, X, Fr(rec['alpha0']), Fr(rec['beta0']), Fr(rec['beta0']) / x[SP.index(X)] * t)))
            res.append('kon=%.3g*kmax: sign(ab)=%+d, sign(l1)=%+d' % (float(t), (aa * bb > 0) - (aa * bb < 0), (l1 > 0) - (l1 < 0)))
        print(net, X, 'w=%s' % w, ' | '.join(res), flush=True); break
