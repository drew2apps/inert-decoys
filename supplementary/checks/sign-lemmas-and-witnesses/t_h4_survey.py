"""check `sign-lemmas-and-witnesses` H4: study `sign-lemmas-and-witnesses`'s 21 random BT points; check `sign-lemmas-and-witnesses` a, b (own code) at study's realisation (kon = beta/(2 x_X)) compared
with study's a/b, then a(kon), b(kon) on the whole realisable interval kon in (0, beta/x_X)."""
import sys, os, json, math
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_bt import *
B = '../../results/sign-lemmas-and-witnesses/bt/'
SP = ['M', 'Mp', 'Mpp', 'E', 'F', 'ME', 'MpE', 'MppF', 'MpF']
RX = [('M+E', 'ME'), ('ME', 'Mp+E'), ('Mp+E', 'MpE'), ('MpE', 'Mpp+E'), ('Mpp+F', 'MppF'), ('MppF', 'Mp+F'), ('Mp+F', 'MpF'), ('MpF', 'M+F')]
REV = [('ME', 'M+E'), ('MpE', 'Mp+E'), ('MppF', 'Mpp+F'), ('MpF', 'Mp+F')]
CYC = {'NINE': [[0, 1, 6, 7], [2, 3, 4, 5]]}; CYC['NINE_R'] = CYC['NINE'] + [[0, 8], [2, 9], [4, 10], [6, 11]]
out = []; agree = 0; flips = 0; a0zero = 0
for f in ('bt_survey_NINE_1.json', 'bt_survey_NINE_R_2.json'):
    for rec in json.load(open(B + f)):
        net = rec['net']; rx = RX + (REV if net == 'NINE_R' else []); X = rec['X']
        x = [Fr(t) for t in rec['x']]; c = [Fr(t) for t in rec['c']]
        v = [Fr(0)] * len(rx)
        for cj, mode in zip(c, CYC[net]):
            for r in mode: v[r] += cj
        N, Y = stoich(SP, rx)
        k = [v[j] / math.prod([x[s] ** Y[s][j] for s in range(9)]) for j in range(len(rx))]
        al, be = Fr(rec['alpha0']), Fr(rec['beta0']); xX = x[SP.index(X)]; km = be / xX
        a, b = bt(System(*extend(SP, rx, k, x, X, al, be, km / 2)))
        la, lb = Fr(rec['a']), Fr(rec['b']); ok = (a / b == la / lb); agree += ok
        a1, b1 = bt(System(*extend(SP, rx, k, x, X, al, be, km / 4)))
        sa, sb = (a - a1) / (km / 4), (b - b1) / (km / 4); A0, B0 = a - sa * km / 2, b - sb * km / 2
        a0zero += (A0 == 0)
        roots = [t for t in ((-A0 / sa) if sa else None, (-B0 / sb) if sb else None) if t is not None and 0 < t < km]
        sg = lambda t: ((A0 + sa * t) * (B0 + sb * t) > 0) - ((A0 + sa * t) * (B0 + sb * t) < 0)
        signs = sorted({sg(km * Fr(i, 1000)) for i in range(1, 1000)})
        flips += len(signs) > 1
        print('%-6s %-4s a/b matches lane: %s  lane sign(ab) %+d  a(0)=%s  sign(ab) on (0,kmax): %s  zero crossings in range: %s'
              % (net, X, ok, rec['sign_ab'], A0, signs, ['%.3g*kmax' % float(t / km) for t in roots]), flush=True)
        out.append(dict(net=net, X=X, a_over_b_matches=ok, lane_sign_ab=rec['sign_ab'], a_at_kon0=str(A0), sign_ab_set=signs,
                        crossings=[str(t / km) for t in roots]))
print('a/b agrees with lane at %d of %d; a(kon=0)=0 at %d; sign(ab) changes inside the realisable kon interval at %d of %d'
      % (agree, len(out), a0zero, flips, len(out)))
json.dump(out, open('h4_survey.json', 'w'), indent=1)
