"""Exact integer arithmetic (python-flint) + sympy.
Claim: on NINE_R's positive steady-state set (and on every face where some binding steps are irreversible),
Vassena's T (his (4.10)) > 0, and the other inputs of his Lemma 4.4 / Lemma 5.7 are > 0, so no positive steady
state has a nonzero purely imaginary eigenvalue pair. Run: python3 -I nhr_verify.py (exit 0 = all checks pass)
Needs python-flint, sympy; about 2-3 min, peak RSS about 3-4 GB."""
import sys, os, time, json, resource
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import flint, sympy as sp
from nhr_core import build_c
t0 = time.time(); ok = True
def say(*a): print(f'[{time.time()-t0:6.1f}s {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024:5d}MB]', *a, flush=True)
def check(name, cond):
    global ok
    ok = ok and bool(cond); say(('PASS ' if cond else 'FAIL ') + name)
# --- 1. generic algebra (sympy): Hurwitz expansions and identity (4.11) with T, c0 free -------------
c = sp.symbols('c0:7'); P5s, N5s, P6s, N6s = sp.symbols('P5 N5 P6 N6')
def H(k):
    M = sp.Matrix(6, 6, lambda i, j: c[2*(j+1)-(i+1)] if 0 <= 2*(j+1)-(i+1) <= 6 else 0)
    return sp.expand(M[:k, :k].det())
c0, c1, c2, c3, c4, c5, c6 = c
D2 = c1*c2 - c0*c3; D3 = c3*D2 - c1**2*c4 + c0*c1*c5
D4 = c4*(D3 - c0*c1*c5) - c5*(c2*D2 - 2*c0*c1*c4) - c0**2*c5**2 + c1*c6*D2
B1 = c3*D3 - c1*c5*D2 + c1**3*c6
D5 = c5*D4 - c6*B1
check('Hurwitz minors H2..H5 equal the (4.4) expansions', all(sp.expand(H(k) - e) == 0 for k, e in ((2, D2), (3, D3), (4, D4), (5, D5))))
B2 = P5s*(c2*D2 - 2*c0*c1*c4 + c0**2*(P5s + c5)) - c1*P6s*(c1*c2 - 2*c0*c3)
T = P5s*D4 - P6s*B1 - N5s*B2
sub = {c5: P5s - N5s, c6: P6s - N6s}
lhs = (P6s*D5).subs(sub); rhs = ((N6s*P5s - N5s*P6s)*D4 + c6*(T + N5s*B2)).subs(sub)
check('identity (4.11): P6 D5 = (N6P5 - N5P6) D4 + c6 (T + N5 B2+), c5 = P5-N5, c6 = P6-N6, c0 free', sp.expand(lhs - rhs) == 0)
# Lemma 5.7 algebra: at lam = i w (w real != 0) a root of sum c_k lam^(6-k): D5 = 0 and D3 w^2 ... checked as polynomial identity
# Prop 4.1 (4.5): D2 D5 = (c5 D2 - c1^2 c6) D4 - c6 D3^2
check('Prop 4.1 (4.5)', sp.expand(D2*D5 - ((c5*D2 - c1**2*c6)*D4 - c6*D3**2)) == 0)
# Lemma 5.7 root relation: if g(i w) = 0 (c0 = 1, W = w^2) then Delta3 W = c5 Delta2 - c1^2 c6 and Delta5 = 0
W = sp.Symbol('W'); rs = {c0: 1, c5: c3*W - c1*W**2, c6: W**3 - c2*W**2 + c4*W}   # Im and Re parts of g(i w) solved
check('Lemma 5.7: Delta3 W = c5 Delta2 - c1^2 c6 at an imaginary root', sp.expand((D3*W - (c5*D2 - c1**2*c6)).subs(rs)) == 0)
check('Orlando: Delta5 = 0 at an imaginary root', sp.expand(D5.subs(rs)) == 0)
# --- 2. NINE_R polynomials on the steady-state parametrization -------------------------------------
nn, ctx, cs, P5, P6, c_p, P5p, P6p = build_c(verbose=False)
say('vars', nn)
pc0, pc1, pc2, pc3, pc4, pc5, pc6 = cs
check('c0 == 1', pc0 == 1)
check('P5, P6 are the positive parts of c5, c6 in p (Vassena split)', all(v > 0 for v in P5p.values()) and
      set(P5p) == {m for m, v in c_p[5].items() if v > 0} and set(P6p) == {m for m, v in c_p[6].items() if v > 0})
N5 = P5 - pc5; N6 = P6 - pc6
def allpos(name, P):
    n = len(P); neg = sum(1 for x in P.coeffs() if x < 0)
    check(f'{name}: {n} terms, {neg} negative, has a term free of R1..R4', neg == 0 and n > 0 and
          not P.subs({'R1': 0, 'R2': 0, 'R3': 0, 'R4': 0}).is_zero())
    return P
for nm, P in (('N5', N5), ('N6', N6), ('P5', P5), ('P6', P6), ('c1', pc1), ('c2', pc2), ('c3', pc3), ('c4', pc4)):
    allpos(nm, P)
allpos('N6P5 - N5P6', N6*P5 - N5*P6)
d2 = allpos('Delta2', pc1*pc2 - pc3)
d3 = allpos('Delta3', pc3*d2 - pc1**2*pc4 + pc1*pc5)
d4 = allpos('Delta4', pc4*(d3 - pc1*pc5) - pc5*(pc2*d2 - 2*pc1*pc4) - pc5**2 + pc1*pc6*d2)
b1 = pc3*d3 - pc1*pc5*d2 + pc1**3*pc6
b2 = allpos('B2+', P5*(pc2*d2 - 2*pc1*pc4 + P5 + pc5) - pc1*P6*(pc1*pc2 - 2*pc3))
del d2, d3
# T = P5 D4 - P6 B1+ - N5 B2+ is formed slice by slice in the variable VS (memory: about 1/10 of the full product)
VS = sys.argv[1] if len(sys.argv) > 1 else 'b4'
iv = nn.index(VS); gv = ctx.gens()[iv]
def slices(P):
    out = []
    while not P.is_zero():
        P0 = P.subs({VS: 0}); out.append(P0)
        q, rem = divmod(P - P0, gv); assert rem.is_zero(); P = q
    return out
zero = ctx.from_dict({})
FA = [(1, slices(P5), slices(d4)), (-1, slices(P6), slices(b1)), (-1, slices(N5), slices(b2))]
del d4, b1, b2
dmax = max(len(f) + len(h) - 2 for _, f, h in FA)
say(f'slicing T in {VS}: degree <= {dmax}')
cert = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'nhr_cert.json')))
assert tuple(cert['vars']) == tuple(nn)
def mono(e): return ctx.from_dict({tuple(e): 1})
S = ctx.from_dict({})
for r in cert['rows']:
    S += r['k'] * mono(r['w']) * (mono(r['dp']) - mono(r['dm']))**2
Smon = {tuple(int(x) for x in m): int(cf) for m, cf in zip(S.monoms(), S.coeffs())}
nT = 0; n0 = 0; negs = {}; badR = []; free = None
for j in range(dmax + 1):
    Tj = zero
    for sg, f, h in FA:
        for i in range(len(f)):
            if 0 <= j - i < len(h): Tj += sg * f[i] * h[j - i]
    nT += len(Tj); cf = Tj.coeffs()
    for idx in [i for i, x in enumerate(cf) if x < 0]:
        m = list(Tj.monomial(idx)); m[iv] = j; negs[tuple(m)] = -int(cf[idx])
    del cf
    for m, sv in Smon.items():
        if m[iv] != j: continue
        mm = list(m); mm[iv] = 0
        if 2*int(Tj[tuple(mm)]) - sv < 0: badR.append(m)
    T0 = Tj.subs({'R1': 0, 'R2': 0, 'R3': 0, 'R4': 0}); n0 += len(T0)
    if free is None:
        for idx in range(0, len(T0), 101):
            m = list(T0.monomial(idx)); m[iv] = j
            if tuple(m) not in Smon and T0.coefficient(idx) > 0: free = tuple(m); break
    say(f'  slice {VS}^{j}: {len(Tj)} terms; negatives so far {len(negs)}')
    del Tj
say('T expanded:', nT, 'terms;', len(negs), 'negative;', n0, 'terms at R1=..=R4=0 (NINE; the independent NINE expansion found 851,372)')
check('T at R = 0 has 851,372 terms (matches the independent NINE expansion count)', n0 == 851372)
check(f'every negative term of T is a monomial of the certificate ({len(negs)} negatives, {len(cert["rows"])} rows)',
      set(negs) <= set(Smon))
check(f'R = 2T - S has no negative coefficient (checked on the {len(Smon)} monomials of S; elsewhere R = 2T and T has no other negative term)', not badR and set(negs) <= set(Smon))
check(f'R has a positive term free of R1..R4 (so T > 0 for all R_i >= 0): {free}', free is not None)
say('ALL PASS' if ok else 'SOME CHECK FAILED')
sys.exit(0 if ok else 1)
