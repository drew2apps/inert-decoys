"""check `index-theorem` independent recheck of study `index-theorem` item 6 (published Markevich, BIOMD0000000026).
Inputs shared with the study: check `markevich-no-hopf`'s SBML reader (network + published constants) and its free coordinates (M, E, F).
Own: (1) completeness of the parametrisation (the 8 other species are the UNIQUE solution of the steady-state
equations given M, MAPKK, MKP3 > 0: linear system, rank check in sympy); (2) Jacobian; (3) charpoly by
Faddeev-LeVerrier over Q[m,e,f]; (4) Hurwitz determinants by Laplace expansion with memo (no Bareiss).
Usage: python3 -I t_mk.py X|core"""
import sys, os, json, time, itertools
sys.path.insert(0, '../../results/markevich-no-hopf')
import flint, sympy as sp
from fractions import Fraction as Fr
from symb import exact_params
from rmodel import SP, RX, KNAMES, Y, N
Xname = sys.argv[1]
d = exact_params({})
n = len(SP); nr = len(RX)
k = [d[nm] for nm in KNAMES]
# (1) parametrisation completeness, in sympy
sym = {s: sp.Symbol(s, positive=True) for s in SP}
ks = [sp.Rational(e.numerator, e.denominator) for e in k]
rate = [ks[j] * sp.prod([sym[SP[s]] ** int(Y[j, s]) for s in range(n)]) for j in range(nr)]
f = [sp.expand(sum(int(N[i, j]) * rate[j] for j in range(nr))) for i in range(n)]
free = ['M', 'MAPKK', 'MKP3']; unk = [sym[s] for s in SP if s not in free]
A, b = sp.linear_eq_to_matrix(f, unk)
assert all(sp.Poly(e, *unk).total_degree() <= 1 for e in f), 'not linear in the bound/other species'
rk = A.rank(); print('linear system in', len(unk), 'unknowns, rank', rk)
sol = sp.solve(f, unk, dict=True); assert len(sol) == 1
ctx = flint.fmpq_mpoly_ctx.get(('m', 'e', 'f'), 'degrevlex'); m, e, ff = ctx.gens()
q = lambda r: flint.fmpq(r.numerator, r.denominator)
def to_mp(expr):
    # substitute M = m f^2, MAPKK = e, MKP3 = f and convert; must be a polynomial
    ex = sp.factor(expr.subs({sym['M']: sp.Symbol('m') * sp.Symbol('f') ** 2, sym['MAPKK']: sp.Symbol('e'), sym['MKP3']: sp.Symbol('f')}))
    P = sp.Poly(sp.cancel(ex), sp.Symbol('m'), sp.Symbol('e'), sp.Symbol('f'))
    out = ctx.from_dict({})
    for mon, c in P.terms():
        out = out + ctx.from_dict({mon: q(Fr(int(sp.fraction(c)[0]), int(sp.fraction(c)[1])))})
    return out
x = []
for s in SP:
    x.append(to_mp(sym[s] if s in free else sol[0][sym[s]]))
print('parametrisation polynomial in (m,e,f): ok; term counts', [len(t) for t in x])
zero = ctx.from_dict({}); one = ctx.from_dict({(0, 0, 0): 1})
# steady state identically
for i in range(n):
    acc = zero
    for j in range(nr):
        if N[i, j]:
            r = q(k[j]) * one
            for s in range(n):
                for _ in range(int(Y[j, s])): r = r * x[s]
            acc = acc + int(N[i, j]) * r
    assert acc == 0
# (2) Jacobian d f_i / d x_s
J = [[zero] * n for _ in range(n)]
for j in range(nr):
    for s in range(n):
        if not Y[j, s]: continue
        dv = q(k[j]) * int(Y[j, s]) * one
        for o in range(n):
            pw = int(Y[j, o]) - (1 if o == s else 0)
            for _ in range(pw): dv = dv * x[o]
        for i in range(n):
            if N[i, j]: J[i][s] = J[i][s] + int(N[i, j]) * dv
ix = SP.index(Xname) if Xname != 'core' else None
A = [[J[a][b] for b in range(n) if b != ix] for a in range(n) if a != ix]
nn = len(A)
# (3) Faddeev-LeVerrier: c[n]=1, M1 = I, c_{n-1} = -tr(A); M_k = A M_{k-1} + c_{n-k+1} I; c_{n-k} = -tr(A M_k)/k
t0 = time.time()
c = [zero] * (nn + 1); c[nn] = one
Mk = [[one if i == j else zero for j in range(nn)] for i in range(nn)]
def mm(P, Q): return [[sum((P[i][t] * Q[t][j] for t in range(nn)), zero) for j in range(nn)] for i in range(nn)]
AM = mm(A, Mk); c[nn - 1] = -sum((AM[i][i] for i in range(nn)), zero)
for kk in range(2, nn + 1):
    Mk = [[AM[i][j] + (c[nn - kk + 1] if i == j else zero) for j in range(nn)] for i in range(nn)]
    AM = mm(A, Mk)
    c[nn - kk] = -sum((AM[i][i] for i in range(nn)), zero) * flint.fmpq(1, kk)
low = 0
while c[low] == 0: low += 1
a = list(reversed(c[low:]))  # HIGH -> LOW: a[0] = 1, ..., a[deg] = constant
deg = len(a) - 1
print(Xname, 'charpoly %.1fs zero roots %d reduced degree %d' % (time.time() - t0, low, deg),
      'coef neg terms', [sum(1 for _, cf in t.terms() if cf < 0) for t in a], 'zero coefs', [t == 0 for t in a].count(True))
# (4) Hurwitz determinants by Laplace expansion along rows, memo on column set
def hurwitz(kk):
    Hm = [[(a[2 * (j + 1) - (i + 1)] if 0 <= 2 * (j + 1) - (i + 1) <= deg else zero) for j in range(kk)] for i in range(kk)]
    memo = {}
    def det(row, cols):
        if row == kk: return one
        key = (row, cols)
        if key in memo: return memo[key]
        acc = zero; sgn = 1
        for idx, cc in enumerate(cols):
            if Hm[row][cc] != 0:
                sub = det(row + 1, cols[:idx] + cols[idx + 1:])
                if sub != 0: acc = acc + (sgn * Hm[row][cc]) * sub
            sgn = -sgn
        memo[key] = acc; return acc
    return det(0, tuple(range(kk)))
out = dict(X=Xname, zero_roots=low, degree=deg, coef_neg=[sum(1 for _, cf in t.terms() if cf < 0) for t in a],
           coef_terms=[len(t) for t in a], H=[])
for kk in range(1, deg):
    t0 = time.time(); h = hurwitz(kk)
    out['H'].append(dict(k=kk, terms=len(h), neg=sum(1 for _, cf in h.terms() if cf < 0)))
    print('H%d terms %d neg %d (%.1fs)' % (kk, len(h), out['H'][-1]['neg'], time.time() - t0), flush=True)
out['all_positive'] = all(t != 0 for t in a) and all(cn == 0 for cn in out['coef_neg']) and all(h['neg'] == 0 and h['terms'] > 0 for h in out['H'])
print(json.dumps(out))
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'mk_%s.json' % Xname), 'w'), indent=1)
