"""Exact witness points for DFC_R cited in the text (evidence and counterexamples, not certificates).

certs/witnesses/h2rp_negative_R0.json : a point of R0 = {D6 < 0 < r6} of DFC_R where the sufficient condition
  H2r' (= P_delta, lib/conditions.py) is negative, while r and q* = p*/lambda are Hurwitz and H2 holds
  (a1 < d2 < a2: d2 lies between the roots of x^2 - a2 x + a4, a_k = r_k + h* D_k, h* = r6/E).
  So "H2 via H2r'" is not a route for DFC_R.
certs/witnesses/h2_tight_points.json : points of R0 where H2 holds with relative gap (a2 - d2)/d1 near 1e-11.
All arithmetic is exact (Fractions), with r_k, D_k from builder 1, and cross-checked with builder 2 mod p.
Planted control --plant face: the witness with c2 = c3 = c4 = c5 = 0 (DFC face), where H2r' >= 0 (must FAIL).
"""
import sys, os, json
from fractions import Fraction as Fr
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
from lib import builder, builder2_modp as B2, conditions, runinfo as RI
from lib.polyeval import eval_exact, eval_flint_mod, PRIMES
plant = sys.argv[sys.argv.index('--plant') + 1] if '--plant' in sys.argv else None
ctx, names, r, D = builder.build('DFC_R')
rd = [p.to_dict() for p in r]; Dd = [p.to_dict() for p in D]


def hurwitz_minors(a):        # a[0..n], a[0] = 1; leading Hurwitz minors Delta_1..Delta_{n-1} (exact)
    n = len(a) - 1
    import itertools
    def coef(k): return a[k] if 0 <= k <= n else Fr(0)
    out = []
    for k in range(1, n):
        M = [[coef(2 * (j + 1) - (i + 1)) for j in range(k)] for i in range(k)]
        # exact Gaussian elimination
        M = [row[:] for row in M]; det = Fr(1)
        for c in range(k):
            piv = next((rr for rr in range(c, k) if M[rr][c] != 0), None)
            if piv is None: det = Fr(0); break
            if piv != c: M[c], M[piv] = M[piv], M[c]; det = -det
            det *= M[c][c]
            for rr in range(c + 1, k):
                f = M[rr][c] / M[c][c]
                for cc in range(c, k): M[rr][cc] -= f * M[c][cc]
        out.append(det)
    return out


def sign_P_plus_Q_sqrt(P, Q, Dl):     # sign of P + Q sqrt(Dl), Dl > 0
    if P >= 0 and Q >= 0: return 1 if (P > 0 or Q > 0) else 0
    if P <= 0 and Q <= 0: return -1
    s = P * P - Q * Q * Dl
    return (1 if P > 0 else -1) if s > 0 else (-1 if P > 0 else 1) if s < 0 else 0


def check(pt):
    c = [Fr(x) for x in pt['c']]; h = pt['h']
    if plant == 'face':
        c[2] = c[3] = c[4] = c[5] = Fr(0)
    xs = c + [Fr(h[n]) for n in names[6:]]
    rv = [eval_exact(p, xs) for p in rd]; Dv = [eval_exact(p, xs) for p in Dd]
    E = -Dv[6]; inR0 = E > 0 and rv[6] > 0
    hs = rv[6] / E
    a = [rv[k] + hs * Dv[k] for k in range(7)]
    rH = all(x > 0 for x in rv[1:]) and all(m > 0 for m in hurwitz_minors(rv))
    qH = a[6] == 0 and all(x > 0 for x in a[1:6]) and all(m > 0 for m in hurwitz_minors(a[:6]))
    h2rp = conditions.value('H2rp', rv, Dv)      # the formula evaluated on the exact values of r_k, D_k
    r1, r3, r5 = rv[1], rv[3], rv[5]; Dl = r3 * r3 - 4 * r1 * r5
    # H2: d2 = (r3 + sqrt(Dl))/(2 r1) strictly between the roots of x^2 - a2 x + a4
    P = r3 * r3 + Dl - 2 * a[2] * r1 * r3 + 4 * a[4] * r1 * r1; Q = 2 * r3 - 2 * a[2] * r1
    h2 = Dl > 0 and sign_P_plus_Q_sqrt(P, Q, Dl) < 0
    return dict(inR0=inR0, r_Hurwitz=rH, q_Hurwitz=qH, H2rp_negative=h2rp < 0, H2=h2, fold_hM=float(hs))


# builder 2 agreement at random points (exact polynomials vs numeric char poly mod p)
import random
rng = random.Random(3); b2 = True
for p in PRIMES:
    xs = [rng.randrange(1, p) for _ in names]
    rv, Dv = B2.rD_mod('DFC_R', xs[:6], xs[6:], p)
    b2 &= all(eval_flint_mod(r[k], xs, p) == rv[k] and eval_flint_mod(D[k], xs, p) == Dv[k] for k in range(1, 7))
w = json.load(open(os.path.join(ROOT, 'certs', 'witnesses', 'h2rp_negative_R0.json')))
res = check(w)
RI.log('H2r\' witness:', res)
ok = b2 and res['inR0'] and res['r_Hurwitz'] and res['q_Hurwitz'] and res['H2rp_negative'] and res['H2']
tight = json.load(open(os.path.join(ROOT, 'certs', 'witnesses', 'h2_tight_points.json')))
for i, t in enumerate(tight):
    rt = check(t)
    RI.log('tight point %d: %s (recorded gap/d1 %.3g)' % (i, rt, t['gap_over_d1']))
    ok &= rt['inR0'] and rt['r_Hurwitz'] and rt['q_Hurwitz'] and rt['H2'] and (rt['H2rp_negative'] == t['H2rp_negative'])
RI.finish(ok, builder2_agrees=b2, witness=res, tight_points=len(tight), plant=plant)
