"""Prop. R2R, the computation on the face F0 = {hME = hMpE = 0} (DFC_R, decoy on M), and the coefficient signs of l1.
  l1 = Dh3 r1 - r3 = (D3 r1 - D1 r3)/b1 (b1 = c0 + c2): 1,107 terms in the flux variables, none negative (D3 r1 - D1 r3
       itself: 2,156 terms, none negative);
  N b1^2 = r1 L0^2 - r3 L0 L1 + r5 L1^2 (L1 = D3 r1 - D1 r3, L0 = D5 r1 - D1 r5), restricted to hME = hMpE = 0:
       1,378,542 terms, none positive (and not zero).
This is the sign of N on a boundary face only; by itself it says nothing about the interior of R0^R (the interior
statement of Prop. R2R is not in this package).  Two builders: builder 1 (lib/builder.py) and an independent one
(checks/indep/rb.py); their r_k, D_k must be identical.  Controls built in (must change the sign pattern): one r3
coefficient + 1 on the face gives positive terms (1,808 expected), D5 -> 2 D5 gives positive terms.
Planted control --plant r3 runs the face check with the perturbed r3 and must FAIL.
usage: python3 -I r2r_face.py [--plant r3]"""
import sys, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'checks', 'indep'))
import flint
from lib import builder, runinfo as RI
import rb
plant = sys.argv[sys.argv.index('--plant') + 1] if '--plant' in sys.argv else None
ok = True
def check(name, cond):
    global ok
    ok = ok and bool(cond); RI.log(('PASS ' if cond else 'FAIL ') + name)
ctx, names, r, D = builder.build('DFC_R')
ctx2, r2, D2 = rb.build_sym()
n2 = [str(v) for v in ctx2.gens()]; iM = n2.index('hM')
def conv(p):
    out = {}
    for m, c in p.to_dict().items():
        m = [int(x) for x in m]; assert m[iM] == 0
        out[tuple(m[:iM] + m[iM + 1:])] = int(c)
    return ctx.from_dict(out)
assert [x for x in n2 if x != 'hM'] == list(names)
check('builder 1 and the independent builder give the same r_k, D_k (DFC_R)', all(conv(a) == b for a, b in zip(r2, r)) and all(conv(a) == b for a, b in zip(D2, D)))
del ctx2, r2, D2
g = dict(zip(names, ctx.gens())); b1 = g['c0'] + g['c2']
cnt = lambda p: (len(p), sum(1 for c in p.coeffs() if c > 0), sum(1 for c in p.coeffs() if c < 0))
L1 = D[3] * r[1] - D[1] * r[3]; l1, rem = divmod(L1, b1)
check('l1 = (D3 r1 - D1 r3)/b1 exact; l1: %d terms, %d positive, %d negative; D3 r1 - D1 r3: %d terms, %d negative' % (cnt(l1) + (len(L1), cnt(L1)[2])),
      rem.is_zero() and cnt(l1) == (1107, 1107, 0) and cnt(L1) == (2156, 2156, 0))
iME, iMpE = names.index('hME'), names.index('hMpE')
def face(p): return p.subs({'hME': 0, 'hMpE': 0})
def Nb(rr, DD):
    L1 = DD[3] * rr[1] - DD[1] * rr[3]; L0 = DD[5] * rr[1] - DD[1] * rr[5]
    return rr[1] * L0 * L0 - rr[3] * L0 * L1 + rr[5] * L1 * L1
rf = [face(p) for p in r]; Df = [face(p) for p in D]
def bump_r3(rf):
    d = rf[3].to_dict(); k0 = next(iter(d)); d[k0] = int(d[k0]) + 1; rp = list(rf); rp[3] = ctx.from_dict(d); return rp
if plant == 'r3':
    rf = bump_r3(rf)
N = Nb(rf, Df)
t = cnt(N)
check('N b1^2 on the face hME = hMpE = 0: %d terms, %d positive, %d negative (expected 1,378,542 terms, none positive)' % t,
      t[0] == 1378542 and t[1] == 0 and not N.is_zero())
del N
if plant is None:
    t = cnt(Nb(bump_r3(rf), Df))
    check('control: one r3 coefficient + 1 on the face gives %d positive terms (1,808 expected)' % t[1], t[1] == 1808)
    Dq = list(Df); Dq[5] = 2 * Df[5]; t = cnt(Nb(rf, Dq))
    check('control: D5 -> 2 D5 on the face gives %d positive terms' % t[1], t[1] > 0)
RI.finish(ok, plant=plant)
