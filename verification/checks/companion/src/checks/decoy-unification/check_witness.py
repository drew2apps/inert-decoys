"""Independent rebuild of the cascade witness with independent code.
Reads ONLY the numbers (state, fluxes, bracket) from the study's JSON; rebuilds network, Jacobian, reduced
characteristic polynomial in t = 1/x_N0 (exactly affine in t), Hurwitz minors (exact interpolation in t), own Sturm
counts, transversality, numeric spectrum at the crossing, sequestration fractions."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from flint import fmpq_poly, fmpq, fmpq_mat
import mpmath as mp
from check_lib import species, is_steady, jacobian, rank_cons, cpoly
mp.mp.dps = 60
W = json.load(open(sys.argv[1]))
rx = [({'M0':1,'E':1},{'M0E':1},'bE0'), ({'M0E':1},{'M1':1,'E':1},'cE0'),
      ({'M1':1,'E':1},{'M1E':1},'bE1'), ({'M1E':1},{'M2':1,'E':1},'cE1'),
      ({'M2':1,'F':1},{'M2F':1},'bF2'), ({'M2F':1},{'M1':1,'F':1},'cF2'),
      ({'M1':1,'F':1},{'M1F':1},'bF1'), ({'M1F':1},{'M0':1,'F':1},'cF1'),
      ({'N0':1,'M2':1},{'C':1},'bN'), ({'C':1},{'N1':1,'M2':1},'cN'),
      ({'N1':1,'G':1},{'D':1},'bG'), ({'D':1},{'N0':1,'G':1},'cG')]
sps = species(rx); print('species', len(sps), sps)
x = {k: Fr(v) for k, v in W['state'].items()}; v = {k: Fr(z) for k, z in W['fluxes'].items()}
assert set(x) == set(sps) and set(v) == {r[2] for r in rx}
print('all concentrations > 0:', all(z > 0 for z in x.values()), ' all fluxes > 0:', all(z > 0 for z in v.values()))
print('steady state:', is_steady(rx, sps, v))
cons = rank_cons(rx, sps); s = len(sps) - cons; print('conservation laws', cons, ' s =', s)
k = {r[2]: v[r[2]] / (x[list(r[0])[0]] * (x[list(r[0])[1]] if len(r[0]) > 1 else 1)) for r in rx}
print('rate constants all positive:', all(z > 0 for z in k.values()))

def redpoly(t):
    xs = dict(x); xs['N0'] = 1 / t
    co = cpoly(jacobian(rx, sps, xs, v))
    assert all(z == 0 for z in co[:cons]) and co[cons] != 0
    return co[cons:]                       # low->high, monic of degree s
t0, t1 = Fr(1), Fr(2)
A0, A1 = redpoly(t0), redpoly(t1)
A = [(a0 - t0 * (a1 - a0) / (t1 - t0), (a1 - a0) / (t1 - t0)) for a0, a1 in zip(A0, A1)]   # a_i(t) = A + B t (affine: J = M diag(h))
tt = Fr(37, 11); assert redpoly(tt) == [a + b * tt for a, b in A], 'affinity check failed'
print('coefficients affine in t: verified at an extra point')
def coeffs_at(t): return [a + b * t for a, b in A]     # low->high

def hurwitz_minor(co_lowhigh, kk):
    a = co_lowhigh[::-1]; n = len(a) - 1                 # a[0]=1 leading
    def ac(i): return a[i] if 0 <= i <= n else Fr(0)
    M = fmpq_mat([[fmpq(ac(2*(j+1)-(i+1)).numerator, ac(2*(j+1)-(i+1)).denominator) for j in range(kk)] for i in range(kk)])
    d = M.det(); return Fr(int(d.p), int(d.q))
def F(z): return fmpq(z.numerator, z.denominator)
def minor_poly(kk):
    pts = [Fr(j + 1, 7) for j in range(kk + 2)]          # degree <= kk, one extra point as a check
    vals = [hurwitz_minor(coeffs_at(t), kk) for t in pts]
    xs_ = pts[:kk+1]; ys = vals[:kk+1]
    P = fmpq_poly([0])
    for i, xi in enumerate(xs_):
        L = fmpq_poly([1])
        for j, xj in enumerate(xs_):
            if j != i: L = L * fmpq_poly([F(-xj), 1]) / F(xi - xj)
        P += L * fmpq(ys[i].numerator, ys[i].denominator)
    chk = P(fmpq(pts[-1].numerator, pts[-1].denominator)); assert Fr(int(chk.p), int(chk.q)) == vals[-1], 'interp check'
    return P

def ev(P, t): r = P(F(t)); return Fr(int(r.p), int(r.q))
def sturm_count(P, lo, hi):
    """number of distinct real roots of P in (lo, hi], by own Sturm sequence"""
    seq = [P, P.derivative()]
    while seq[-1].degree() > 0:
        r = seq[-2] % seq[-1]
        if r.degree() < 0 or r == 0: break
        seq.append(-r)
    def V(t):
        vals = [ev(Q, t) for Q in seq]; vals = [z for z in vals if z != 0]
        return sum(1 for i in range(len(vals)-1) if (vals[i] > 0) != (vals[i+1] > 0))
    return V(lo) - V(hi)

lo, hi = Fr(W['bracket'][0]), Fr(W['bracket'][1]); assert lo < hi
print('bracket t in [%.6g, %.6g], relative width %.3g; realised t=1/x_N0 = %.6g' % (lo, hi, (hi-lo)/lo, 1/x['N0']))
# a_s(t) affine
a_s = A[0]; print('a_s(lo) > 0, a_s(hi) > 0 (affine => positive on bracket):', a_s[0] + a_s[1]*lo > 0, a_s[0] + a_s[1]*hi > 0)
ok_low = True
for kk in range(1, s - 1):
    Pk = minor_poly(kk)
    nroots = sturm_count(Pk, lo, hi); pos = ev(Pk, lo) > 0
    ok_low &= (nroots == 0 and pos)
    print(' H_%d: deg %d, roots in bracket %d, positive at lo %s' % (kk, Pk.degree(), nroots, pos))
H = minor_poly(s - 1)
g = H.gcd(H.derivative())
print('H_%d: deg %d, distinct roots in (lo,hi]: %d, sign lo %+d hi %+d, square-free part gcd deg %d, gcd roots in bracket %d'
      % (s-1, H.degree(), sturm_count(H, lo, hi), (ev(H, lo) > 0) - (ev(H, lo) < 0), (ev(H, hi) > 0) - (ev(H, hi) < 0),
         g.degree(), sturm_count(g, lo, hi) if g.degree() > 0 else 0))
print('LOW MINORS POSITIVE ON BRACKET:', ok_low)
# locate t* numerically, spectrum there
a_, b_ = mp.mpf(lo.numerator)/lo.denominator, mp.mpf(hi.numerator)/hi.denominator
Hc = [mp.mpf(int(c.p))/int(c.q) for c in H.coeffs()]
f = lambda t: sum(c * t**i for i, c in enumerate(Hc))
lo_, hi_ = lo, hi
for _ in range(200):
    mid = (lo_ + hi_) / 2
    if (ev(H, mid) > 0) == (ev(H, lo_) > 0): lo_ = mid
    else: hi_ = mid
ts = mp.mpf(lo_.numerator) / lo_.denominator
co = [mp.mpf(a.numerator)/a.denominator + mp.mpf(b.numerator)/b.denominator * ts for a, b in A]
roots = mp.polyroots(co[::-1], maxsteps=2000, extraprec=2000)
roots = sorted(roots, key=lambda z: -mp.re(z))
print('t* =', mp.nstr(ts, 15), ' spectrum at t* (reduced, s=%d):' % s)
for z in roots: print('   ', mp.nstr(z, 10))
# transversality: d Re(lambda)/dt at t*: Re of -dp/dt / dp/dlambda at the imaginary root
lamc = min([z for z in roots if mp.im(z) > 0], key=lambda z: abs(mp.re(z)))
dpdt = sum(mp.mpf(b.numerator)/b.denominator * lamc**i for i, (a, b) in enumerate(A))
dpdl = sum(i * co[i] * lamc**(i-1) for i in range(1, len(co)))
print('crossing root', mp.nstr(lamc, 12), '  dRe(lambda)/dt =', mp.nstr(mp.re(-dpdt/dpdl), 8))
print('omega target', W['omega_target'], '=', float(Fr(W['omega_target'])))
M2tot = x['M2'] + x['M2F'] + x['C']; Mtot = sum(x[s_] for s_ in ['M0','M1','M2','M0E','M1E','M2F','M1F','C'])
print('C/(M2+M2F+C) = %.4f ; C/(M2+C) = %.5f ; C/M_total = %.4f ; N-phospho fraction (N1+D)/Ntot = %.2e'
      % (x['C']/M2tot, x['C']/(x['M2']+x['C']), x['C']/Mtot, (x['N1']+x['D'])/(x['N0']+x['C']+x['N1']+x['D'])))
print('k_bG, k_cG (fast phosphatase) =', float(k['bG']), float(k['cG']), ' slowest core rate const', float(min(k[r] for r in k if r[1] in 'EF')))
