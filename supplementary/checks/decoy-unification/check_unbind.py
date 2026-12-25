"""Robustness: does the certified crossing survive adding UNBINDING to every complex (Huang-Ferrell /
Hell-Rendall MM-MA form X+E <-> XE -> Y+E)?  Same state; unbinding flux = theta * catalytic flux on all six
complexes (binding flux = (1+theta) * catalytic).  Exact Hurwitz/Sturm certification in t = 1/x_N0 on a small
rational bracket around each root of H_{s-1} found in [t0/3, 3 t0]."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'check_witness.py')).read()
pre = src.split("sps = species(rx)")[0]
exec(pre.replace("W = json.load(open(sys.argv[1]))", "W = json.load(open(sys.argv[1]))"))
theta = Fr(sys.argv[2])
cpl = {'bE0':('M0E','M0','E'), 'bE1':('M1E','M1','E'), 'bF2':('M2F','M2','F'), 'bF1':('M1F','M1','F'), 'bN':('C','N0','M2'), 'bG':('D','N1','G')}
v = {k: Fr(z) for k, z in W['fluxes'].items()}
if theta > 0:
    for b, (cx, s1, s2) in cpl.items():
        cat = v[b]; rx.append(({cx:1}, {s1:1, s2:1}, 'u'+b)); v['u'+b] = theta*cat; v[b] = cat*(1+theta)
W2 = dict(W); W2['fluxes'] = {k: str(z) for k, z in v.items()}
body = src.split("sps = species(rx)")[1]
body = body.replace("x = {k: Fr(v) for k, v in W['state'].items()}; v = {k: Fr(z) for k, z in W['fluxes'].items()}",
                    "x = {k: Fr(vv) for k, vv in W['state'].items()}")
body = body.replace("assert set(x) == set(sps) and set(v) == {r[2] for r in rx}", "assert set(x) == set(sps) and set(v) == {r[2] for r in rx}")
body = body.split("lo, hi = Fr(W['bracket'][0])")[0]
exec("sps = species(rx)" + body)
print('theta =', theta, ' reactions', len(rx))
H = minor_poly(s - 1); t0r = 1 / x['N0']
# isolate roots of H in [t0/3, 3 t0] by bisection on Sturm counts
def isolate(P, a, b, out):
    n = sturm_count(P, a, b)
    if n == 0: return
    if n == 1 and (b - a) / a < Fr(1, 10**7): out.append((a, b)); return
    m = (a + b) / 2; isolate(P, a, m, out); isolate(P, m, b, out)
roots = []; isolate(H, t0r / 100, 100 * t0r, roots)
print('roots of H_%d in [t0/100,100t0]:' % (s - 1), len(roots))
for (a, b) in roots:
    okA = A[0][0] + A[0][1]*a > 0 and A[0][0] + A[0][1]*b > 0
    lows = [(sturm_count(minor_poly(kk), a, b) == 0 and ev(minor_poly(kk), a) > 0) for kk in range(1, s - 1)]
    sq = H.gcd(H.derivative()); simple = sq.degree() <= 0 or sturm_count(sq, a, b) == 0
    print('  t* in [%.9g, %.9g] (t*/t_realised = %.6f): a_s>0 %s, H_1..H_%d>0 %s, simple %s => certified %s'
          % (a, b, a / t0r, okA, s - 2, all(lows), simple, okA and all(lows) and simple))
