"""check `index-theorem`: rebuild the study-G 3-species counterexample from scratch (own exact code; sympy for elimination)."""
import sys, os, json, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import sympy as sp
from checklib import *

S = ['S0', 'S1', 'S2']
rx = [('S0+S0', 'S0+S2'), ('S1+S1', 'S0+S1'), ('S0+S1', 'S0+S0'), ('S0+S1', 'S1+S1'), ('S2', 'S1'), ('S1+S2', 'S0+S0')]
N, Y = mats(S, rx)
out = {}
# conservation laws
L = sp.Matrix(N).T.nullspace(); out['left_kernel'] = [list(map(str, l)) for l in L]
print('rank N', sp.Matrix(N).rank(), 'left kernel', out['left_kernel'])
# siphons
def is_siphon(Z):
    for j, (a, b) in enumerate(rx):
        prod = [i for i in range(3) if N[i][j] + Y[i][j] > 0]
        if any(i in Z for i in prod) and not any(Y[i][j] > 0 and i in Z for i in range(3)): return False
    return True
sip = [Z for k in range(1, 4) for Z in itertools.combinations(range(3), k) if is_siphon(set(Z))]
out['siphons'] = [[S[i] for i in Z] for Z in sip]; print('siphons', out['siphons'])
# study point
x = [Fr(8), Fr(1, 12), Fr(2, 7)]
v = [Fr(203, 704), Fr(959, 200640), Fr(2, 55), Fr(17, 57), Fr(1, 64), Fr(3, 11)]
assert all(sum(N[a][b] * v[b] for b in range(6)) == 0 for a in range(3))
k = [v[j] / (x[0] ** Y[0][j] * x[1] ** Y[1][j] * x[2] ** Y[2][j]) for j in range(6)]
out['rate_constants'] = [str(e) for e in k]; print('rate constants k1..k6 =', out['rate_constants'], 'all > 0:', all(e > 0 for e in k))
X = sp.symbols('s0 s1 s2', nonnegative=True)
kk = [sp.Rational(e.numerator, e.denominator) for e in k]
f = [sp.expand(sum(N[i][j] * kk[j] * sp.prod([X[s] ** Y[s][j] for s in range(3)]) for j in range(6))) for i in range(3)]
print('ODE:'); [print('  d%s/dt =' % S[i], f[i]) for i in range(3)]
assert sp.expand(sum(f)) == 0
T = sum(sp.Rational(e.numerator, e.denominator) for e in x); out['total'] = str(T)
# all steady states in the class (complex), exact elimination
G = sp.groebner([f[0], f[1], X[0] + X[1] + X[2] - T], X[0], X[1], X[2], order='lex')
uni = [g for g in G.exprs if g.free_symbols <= {X[2]}][0]
U = sp.Poly(uni, X[2]); print('univariate in s2: degree', U.degree(), 'G basis length', len(G.exprs))
rts = U.real_roots()
sols = []
for r in rts:
    sub = [sp.Poly(g.subs(X[2], r), X[0], X[1]) for g in G.exprs if g != uni]
    sol = sp.solve([g.as_expr() for g in sub], [X[0], X[1]], dict=True)
    for s in sol:
        pt = (sp.nsimplify(s[X[0]]), sp.nsimplify(s[X[1]]), r)
        sols.append(pt)
print('real solutions in class:', len(sols))
res = []
for pt in sols:
    vals = [complex(sp.N(e, 40)) for e in pt]
    if any(abs(z.imag) > 1e-30 for z in vals): continue
    vals = [z.real for z in vals]
    sign = ['+' if z > 1e-40 else ('0' if abs(z) < 1e-40 else '-') for z in vals]
    Jn = sp.Matrix(f).jacobian(X).subs(dict(zip(X, pt)))
    cp = sp.Poly(sp.expand((Jn - sp.Symbol('l') * sp.eye(3)).det() * -1), sp.Symbol('l'))
    co = [sp.N(c, 30) for c in cp.all_coeffs()]
    res.append(dict(pt=[float(z) for z in vals], sign=sign, charpoly_HIGH_LOW=[float(c) for c in co]))
    print(' ', [round(z, 8) for z in vals], sign, 'charpoly (l^3..l^0):', [float(c) for c in co])
out['states_in_class'] = res
# boundary steady states anywhere (any total): set each coordinate to zero
bss = []
for Z in [c for k_ in (1, 2) for c in itertools.combinations(range(3), k_)]:
    eqs = [e.subs({X[i]: 0 for i in Z}) for e in f]
    free = [X[i] for i in range(3) if i not in Z]
    sol = sp.solve(eqs, free, dict=True)
    for s in sol:
        if all((s.get(q, q)).is_positive if hasattr(s.get(q, q), 'is_positive') else False for q in free): bss.append((Z, s))
    print('zero set', [S[i] for i in Z], 'solutions', sol)
out['boundary_ss_with_positive_rest'] = len(bss)
# decision at the saddle, per species
J = jac(N, Y, v, x); cl, P = strip(charpoly(J)); print('saddle: zero roots', cl, 'reduced p (LOW->HIGH)', [str(e) for e in P], 'nR(p)', n_rhp(P))
Kv = sp.Matrix(J).nullspace()[0]; print('ker J', list(Kv), 'signs', [sp.sign(e) for e in Kv])
out['saddle_p'] = [str(e) for e in P]; out['ker'] = [str(e) for e in Kv]; out['per'] = {}
for i, Xs in enumerate(S):
    z, R = strip(charpoly(minor(J, i)))
    fires, w = decide(P, R)
    p0, p1 = P[0], P[1]; r0, r1 = R[0], R[1]
    # closed form for d = 2: Re(P conj R) = (p0-w^2)(r0-w^2)+p1 r1 w^2 ; Im/w = p1 r0 - r1 p0 + w^2 (r1 - p1)
    out['per'][Xs] = dict(zero=z, R=[str(e) for e in R], nR=n_rhp(R), fires=fires, r0_sign=int(r0 > 0) - int(r0 < 0),
                          Im_over_w_coeffs=[str(p1 * r0 - r1 * p0), str(r1 - p1)])
    print(Xs, out['per'][Xs])
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cex_rebuild.json'), 'w'), indent=1)
