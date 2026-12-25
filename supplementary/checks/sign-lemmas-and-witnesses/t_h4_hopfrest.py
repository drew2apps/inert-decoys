"""check `sign-lemmas-and-witnesses` H4: at study `decoy-criterion`'s example core state (decoy on MpE), Hopf points on the low-frequency curve: exact (l^2+w^2)
factor, the rest Routh-stable, exact l1 sign at study `sign-lemmas-and-witnesses`'s realisation kon = beta/(2 x_X)."""
import sys, os, json
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_bt import *
from check_beyond import routh_stable, pdiv
e = json.load(open('../../results/decoy-criterion/double_zero_example.json'))
sp, rx = e['species'][:9], [tuple(r) for r in e['reactions'][:8]]
k, x = [Fr(t) for t in e['k'][:8]], [Fr(t) for t in e['x'][:9]]; X = 'MpE'; xX = x[6]
for w in (Fr(1, 2000), Fr(1, 500), Fr(1, 100), Fr(1, 30)):
    al, be = hopf_ab(sp, rx, k, x, X, w); S = System(*extend(sp, rx, k, x, X, al, be, be / (2 * xX)))
    cp = charpoly(S.A); g, rem = pdiv(cp, [w * w, Fr(0), Fr(1)])
    print('w=%s: reduced dim %d, (l^2+w^2) divides: %s, rest Routh-stable: %s, l1 sign: %+d' % (
        w, len(S.A), all(t == 0 for t in rem), routh_stable(g), 1 if l1_exact(S, w) > 0 else -1))
