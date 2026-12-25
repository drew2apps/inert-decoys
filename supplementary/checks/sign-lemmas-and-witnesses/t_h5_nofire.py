"""check `sign-lemmas-and-witnesses` H5: re-verify (exactly, from scratch) the 3-site saddle(s) where no inert binder satisfies p0 r0 < 0, W > 0."""
import sys, os, json
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_bt import charpoly, stoich
from check_beyond import jac, minor, nz
S = ['M0', 'M1', 'M2', 'M3', 'E', 'F', 'M0E', 'M1E', 'M2E', 'M1F', 'M2F', 'M3F']
rx = []
for i in range(3):
    rx += [('M%d+E' % i, 'M%dE' % i), ('M%dE' % i, 'M%d+E' % (i + 1)), ('M%d+F' % (i + 1), 'M%dF' % (i + 1)), ('M%dF' % (i + 1), 'M%d+F' % i)]
N, Y = stoich(S, rx)
for st in [json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'nsite3_nofire_saddle.json')))]:
    x = [Fr(t) for t in st['x']]; v = [Fr(t) for t in st['v']]
    assert all(e > 0 for e in x + v) and all(sum(N[i][r] * v[r] for r in range(len(v))) == 0 for i in range(len(S)))
    J = jac(N, Y, v, x); p = charpoly(J); cz = nz(p); pr = p[cz:]
    print('state x =', st['x']); print(' v =', st['v']); print(' zero mult', cz, 'p0 =', pr[0], '(<0)', pr[0] < 0)
    for i, X in enumerate(S):
        r = charpoly(minor(J, i)); rz = nz(r); rr = r[rz:]
        print('  %-4s r0 %s  W %s' % (X, '+' if rr[0] > 0 else '-', '+' if pr[1] * rr[0] - pr[0] * rr[1] > 0 else '-'), 'X in a law' if rz == cz - 1 else 'NOT in a law')
