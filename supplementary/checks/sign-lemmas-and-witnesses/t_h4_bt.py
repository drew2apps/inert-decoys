"""check `sign-lemmas-and-witnesses` H4: BT coefficients at study `decoy-criterion`'s double-zero example with check `sign-lemmas-and-witnesses`'s own code (check_bt), their dependence on the
binder realisation kon (alpha = kon z and beta = kon x_X + koff fixed), and exact l1 on the Hopf curve."""
import sys, os, json
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_bt import *
e = json.load(open('../../results/decoy-criterion/double_zero_example.json'))
sp, rx = e['species'][:9], [tuple(r) for r in e['reactions'][:8]]
k, x = [Fr(t) for t in e['k'][:8]], [Fr(t) for t in e['x'][:9]]
X = 'MpE'; xX = x[sp.index(X)]; al0, be0 = Fr(2, 37), Fr(1, 37)
def ab(kon, al=al0, be=be0):
    S = System(*extend(sp, rx, k, x, X, al, be, kon)); return bt(S)
a, b = ab(Fr(1, 148))
la, lb = Fr(76, 509833), Fr(-1829692085, 259929687889)
print('lane realisation kon=1/148: R26 a =', a, ' b =', b, ' a/b =', a / b, ' lane a/b =', la / lb, ' equal:', a / b == la / lb, ' sign(ab) =', (a * b > 0) - (a * b < 0))
kmax = be0 / xX
a1, b1 = ab(kmax / 4); a2, b2 = ab(kmax * 3 / 4)
# a, b are affine in kon (B = B_core + kon B_bind; eigenvectors depend on (alpha, beta) only)
sa = (a2 - a1) / (kmax / 2); sb = (b2 - b1) / (kmax / 2)
a0_, b0_ = a1 - sa * kmax / 4, b1 - sb * kmax / 4
for t in (Fr(1, 100), Fr(1, 3)):
    at, bt_ = ab(kmax * t); assert at == a0_ + sa * kmax * t and bt_ == b0_ + sb * kmax * t, 'not affine?'
print('kon range (0, %s); a(kon) = %s + %s kon ; b(kon) = %s + %s kon' % (kmax, a0_, sa, b0_, sb))
za = -a0_ / sa if sa else None; zb = -b0_ / sb if sb else None
print('a = 0 at kon =', za, float(za) if za else None, '; b = 0 at kon =', zb, float(zb) if zb else None, '; kon range ends at', float(kmax))
for t in (Fr(1, 1000), Fr(1, 10), Fr(1, 4), Fr(1, 2), Fr(3, 4), Fr(9, 10), Fr(999, 1000)):
    aa, bb = a0_ + sa * kmax * t, b0_ + sb * kmax * t
    print('  kon = %.3g * kmax: sign(a) %+d sign(b) %+d sign(ab) %+d' % (t, (aa > 0) - (aa < 0), (bb > 0) - (bb < 0), (aa * bb > 0) - (aa * bb < 0)))
# exact l1 on the Hopf curve (rational w), study's realisation and two others
S0 = System(sp, rx, k, x)
for w in (Fr(1, 2000), Fr(1, 100), Fr(1, 30)):
    h = hopf_ab(sp, rx, k, x, X, w)
    if h is None: print('w', w, 'not in quadrant'); continue
    al, be = h; km = be / xX; row = []
    for frac in (Fr(1, 10), Fr(1, 2), Fr(9, 10)):
        S = System(*extend(sp, rx, k, x, X, al, be, km * frac))
        l1 = l1_exact(S, w); row.append('kon=%.1f*kmax: l1=%.4g' % (frac, float(l1)))
    print('w = %s:' % w, '; '.join(row))
