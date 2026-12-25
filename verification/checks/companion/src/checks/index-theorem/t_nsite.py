"""check `index-theorem`: check `sign-lemmas-and-witnesses`'s 3-site 'no-fire' saddle, rebuilt with own network code and own exact decision."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from checklib import *
n = 3
S = ['M0', 'M1', 'M2', 'M3', 'E', 'F', 'M0E', 'M1E', 'M2E', 'M1F', 'M2F', 'M3F']
rx = []
for i in range(n):
    rx += [('M%d+E' % i, 'M%dE' % i), ('M%dE' % i, 'M%d+E' % (i + 1)), ('M%d+F' % (i + 1), 'M%dF' % (i + 1)), ('M%dF' % (i + 1), 'M%d+F' % i)]
N, Y = mats(S, rx)
d = json.load(open('../../checks/sign-lemmas-and-witnesses/nsite3_nofire_saddle.json'))
assert d['species'] == S
x = [Fr(e) for e in d['x']]; v = [Fr(e) for e in d['v']]
assert all(sum(N[a][b] * v[b] for b in range(len(rx))) == 0 for a in range(len(S)))
J = jac(N, Y, v, x); cl, P = strip(charpoly(J))
print('zero roots', cl, 'p0', P[0], 'imag root?', has_imag_root(P), 'nR(p)', n_rhp(P))
out = dict(nRp=n_rhp(P), per={})
for i, X in enumerate(S):
    z, R = strip(charpoly(minor(J, i)))
    if z != cl - 1: continue
    p0, p1, r0, r1 = P[0], P[1], R[0], R[1]
    f, w = decide(P, R)
    row = dict(nR=n_rhp(R), r0pos=r0 > 0, W=float(p1 * r0 - p0 * r1), fires=f)
    if f:
        e = extended_check(S, N, Y, x, v, X, w, P, R)
        row.update(w=str(w), q1=e['q1'], div=e['div'], rest_nR=e['rest_nR'], re_dl_dalpha=float(e['re_dl']))
    out['per'][X] = row; print(X, row)
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'nsite3_recheck.json'), 'w'), indent=1, default=str)
