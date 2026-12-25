"""Exact check of the single-decoy test at one certified multisite Hopf point.
2-site core = site-0/1 reactions of the n-site cycle at the certified state (x_M0 at the midpoint of the isolating
interval of t*).  Exact: core steady, core Hurwitz-stable; for each of the 9 core species, EXACT decision whether
Phi(i w) = p(iw)/r(iw) enters the open second quadrant for some w > 0 (real-root isolation, rational test points)."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import sympy as sp
from flint import fmpq_mat, fmpq
from check_lib import *
C = json.load(open(sys.argv[1]))
x = {k: Fr(v) for k, v in C['concentrations'].items()}; v = {k: Fr(z) for k, z in C['fluxes'].items()}
lo, hi = [Fr(z) for z in C['t_star_isolating_interval']]; x['M0'] = 2 / (lo + hi)
core = [({'M0':1,'E':1},{'M0E':1},'bE0'), ({'M0E':1},{'M1':1,'E':1},'cE0'), ({'M1':1,'E':1},{'M1E':1},'bE1'),
        ({'M1E':1},{'M2':1,'E':1},'cE1'), ({'M2':1,'F':1},{'M2F':1},'bF2'), ({'M2F':1},{'M1':1,'F':1},'cF2'),
        ({'M1':1,'F':1},{'M1F':1},'bF1'), ({'M1F':1},{'M0':1,'F':1},'cF1')]
for lab in list(v):                         # unbinding reactions of sites 0,1 if present
    if lab.startswith('u') and lab[2] in '012' and ((lab[1] == 'E' and lab[2] in '01') or (lab[1] == 'F' and lab[2] in '12')):
        sp_ = f'M{lab[2]}{lab[1]}'; core.append(({sp_:1}, {f'M{lab[2]}':1, lab[1]:1}, lab))
sps = species(core); vc = {r[2]: v[r[2]] for r in core}
print('case', C['case'], ' core reactions', len(core), ' core steady:', is_steady(core, sps, vc))
J = jacobian(core, sps, x, vc); cc = rank_cons(core, sps); p = cpoly(J)[cc:]; s = len(p) - 1
def hurwitz_all(co):
    a = co[::-1]; n = len(a) - 1
    ac = lambda i: a[i] if 0 <= i <= n else Fr(0)
    out = []
    for kk in range(1, n + 1):
        M = fmpq_mat([[fmpq(ac(2*(j+1)-(i+1)).numerator, ac(2*(j+1)-(i+1)).denominator) for j in range(kk)] for i in range(kk)])
        d = M.det(); out.append(Fr(int(d.p), int(d.q)))
    return out
Hs = hurwitz_all(p)
print('core s =', s, ' p0 > 0:', p[0] > 0, ' all Hurwitz minors > 0 (exact => core state asymptotically stable):', all(h > 0 for h in Hs))
w = sp.symbols('w', real=True)
def re_im(co):
    R = sum(sp.Rational(c.numerator, c.denominator) * (sp.I*w)**i for i, c in enumerate(co))
    R = sp.expand(R); return sp.re(R), sp.im(R)
pR, pI = re_im(p)
for X in sps:
    k = sps.index(X); rfull = cpoly(submat(J, [i for i in range(len(sps)) if i != k])); r = rfull[cc-1:]
    assert all(z == 0 for z in rfull[:cc-1]) and len(r) == len(p)
    rR, rI = re_im(r)
    A = sp.Poly(sp.expand(pR*rR + pI*rI), w); B = sp.Poly(sp.expand(pI*rR - pR*rI), w)   # p * conj(r)
    prod = sp.Poly(sp.sqf_part((A*B).as_expr()), w)
    ivs = sorted([iv for iv in prod.intervals(eps=sp.Rational(1, 10**6)) if iv[0][1] > 0], key=lambda z: z[0][0])
    # rational test points: one in each gap between isolating intervals on (0, inf)
    pts = []; left = sp.Rational(0)
    for (a_, b_), _ in ivs:
        a_ = max(a_, 0)
        if a_ > left: pts.append((left + a_) / 2)
        elif left > 0: raise SystemExit('touching isolating intervals; refine')
        left = b_
    pts.append(left + 1 if left > 0 else sp.Rational(1)); pts.append(left * 10 + 10)
    # also test arbitrarily small w: sign of lowest-order terms
    hit = any(A.eval(t) < 0 and B.eval(t) > 0 for t in pts if t > 0)
    # small-w limit: Phi(0)=p0/r0 real; second quadrant near 0 needs p0/r0<0
    print(f'  X={X:4s} r0 sign {"+" if r[0] > 0 else "-"}  positive roots of Re*Im: {len(ivs):2d}  fires (exact): {hit}')
