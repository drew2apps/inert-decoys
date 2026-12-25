"""Exact check of the fold at the worked example (companion Sec. 7, classification Ex. 2.5).
DFC with rate constants (a1,k1,a2,k2,a3,l2,a4,l1) = (2,1,1,1/4,1/2,1/8,16,4) at the state
(M,Mp,Mpp,E,F,ME,MpE,MppF,MpF) = (1,1/4,1,2,1,4,2,4,1); decoy target X = MpE.
Computes p0, p1 (reduced characteristic polynomial), r0, r1 (X clamped: h_X = 0 in J = N diag(v) Y^T diag(h)),
W = p1 r0 - p0 r1, s* = r0/(r0 - p0), p1* = W/(r0 - p0), and checks p1* directly at the fold state
(x_X multiplied by 1/s* at fixed fluxes), where p0 must vanish. Run: python3 -I check_example_fold.py"""
import sympy as sp
R = sp.Rational
SP = ['M', 'Mp', 'Mpp', 'E', 'F', 'ME', 'MpE', 'MppF', 'MpF']
RX = [(['M', 'E'], ['ME']), (['ME'], ['Mp', 'E']), (['Mp', 'E'], ['MpE']), (['MpE'], ['Mpp', 'E']),
      (['Mpp', 'F'], ['MppF']), (['MppF'], ['Mp', 'F']), (['Mp', 'F'], ['MpF']), (['MpF'], ['M', 'F'])]
k = [sp.sympify(t) for t in (2, 1, 1, R(1, 4), R(1, 2), R(1, 8), 16, 4)]
x = dict(zip(SP, [sp.sympify(t) for t in (1, R(1, 4), 1, 2, 1, 4, 2, 4, 1)]))
n, m = len(SP), len(RX)
N = sp.zeros(n, m); Y = sp.zeros(n, m)
for j, (re, pr) in enumerate(RX):
    for s in re: N[SP.index(s), j] -= 1; Y[SP.index(s), j] += 1
    for s in pr: N[SP.index(s), j] += 1
v = [k[j] * sp.prod([x[s] for s in RX[j][0]]) for j in range(m)]
assert N * sp.Matrix(v) == sp.zeros(n, 1), 'not a steady state'
lam = sp.Symbol('lam')
def low2(h):
    c = (N * sp.diag(*v) * Y.T * sp.diag(*h)).charpoly(lam).all_coeffs()   # degree 9, factor lam^3
    assert c[7:] == [0, 0, 0]
    return c[6], c[5]                                                       # constant term p0, coefficient p1
h = [1 / x[s] for s in SP]; i = SP.index('MpE')
p0, p1 = low2(h)
hc = list(h); hc[i] = 0; r0, r1 = low2(hc)
W = p1 * r0 - p0 * r1; s = r0 / (r0 - p0); p1s = W / (r0 - p0)
hf = list(h); hf[i] = h[i] * s; f0, f1 = low2(hf)              # x_X -> x_X / s*
print('p0 =', p0, ' r0 =', r0, ' W =', W)
print('s* =', s, ' p1* (Prop. 8) =', p1s, ' at the fold state: p0 =', f0, ' p1 =', f1)
print('alpha0, beta0 =', p0**2 / W, -p0 * r0 / W)
ok = (p0, r0, W, s, p1s, f0, f1) == (-19, R(19, 2), R(13357, 2), R(1, 3), R(703, 3), 0, R(703, 3)) \
     and (p0**2 / W, -p0 * r0 / W) == (R(2, 37), R(1, 37))
print('EXAMPLE FOLD OK' if ok else 'EXAMPLE FOLD FAIL'); raise SystemExit(0 if ok else 1)
