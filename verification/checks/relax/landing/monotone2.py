"""is the reduced core (layer problem) cooperative w.r.t. some orthant order after eliminating one species
per conservation law? Enumerate all eliminations; check sign-definiteness of off-diagonal Jacobian entries on the
positive orthant (all monomials same sign) and existence of a consistent signature."""
import sympy as sp, itertools
X = sp.symbols('M Mp Mpp E F ME MpE MppF MpF', positive=True); u = sp.Symbol('u', positive=True)
M,Mp,Mpp,E,F,ME,MpE,MppF,MpF = X
k = [2,1,1,sp.Rational(1,4),sp.Rational(1,2),sp.Rational(1,8),16,4]
v = [k[0]*M*E, k[1]*ME, k[2]*Mp*E, k[3]*MpE, k[4]*Mpp*F, k[5]*MppF, k[6]*Mp*F, k[7]*MpF]
rhs = dict(zip(X, [-v[0]+v[7], v[1]-v[2]+v[5]-v[6], v[3]-v[4], -v[0]+v[1]-v[2]+v[3], -v[4]+v[5]-v[6]+v[7], v[0]-v[1], v[2]-v[3], v[4]-v[5], v[6]-v[7]]))
S_tot, K_tot, F_tot = sp.symbols('S K P', positive=True)
laws = {'S': ([M,Mp,Mpp,ME,MpE,MppF,MpF], S_tot), 'K': ([E,ME,MpE], K_tot), 'P': ([F,MppF,MpF], F_tot)}
def sign_def(e):
    e = sp.expand(e)
    if e == 0: return 0
    cs = [c for c in sp.Poly(e, *X, S_tot, K_tot, F_tot).coeffs()]
    if all(c > 0 for c in cs): return 1
    if all(c < 0 for c in cs): return -1
    return None
results = []
for a in laws['S'][0]:
    for b in laws['K'][0]:
        for c in laws['P'][0]:
            if len({a, b, c}) < 3: continue
            # elimination must be solvable: substitute sequentially (linear)
            sol = sp.solve([sum(laws['S'][0]) - S_tot, sum(laws['K'][0]) - K_tot, sum(laws['P'][0]) - F_tot], [a, b, c], dict=True)
            if not sol: continue
            sol = sol[0]
            keep = [x for x in X if x not in (a, b, c)]
            f = [rhs[x].subs(sol) for x in keep]
            J = sp.Matrix(f).jacobian(keep)
            n = 6; signs = {}; bad = []
            for i in range(n):
                for j in range(n):
                    if i == j: continue
                    s = sign_def(J[i, j].subs({S_tot: sum(laws['S'][0]), K_tot: sum(laws['K'][0]), F_tot: sum(laws['P'][0])}))
                    if s is None: bad.append((str(keep[i]), str(keep[j]), str(sp.expand(J[i,j]))))
                    elif s != 0: signs[(i, j)] = s
            # signature search: need d_i d_j s_ij >= 0 for all nonzero entries
            ok_sig = None
            nb=len(bad)
            if True:
                for d in itertools.product([1, -1], repeat=n):
                    if d[0] == -1: continue
                    viol = sum(1 for (i, j), s in signs.items() if d[i]*d[j]*s < 0)
                    if ok_sig is None or viol < ok_sig[1]: ok_sig = (d, viol)
            results.append(((str(a), str(b), str(c)), len(bad), ok_sig, bad[:3]))
for r in results: print(r[0], 'indefinite entries:', r[1], 'signature:', r[2])
print('example indefinite:', [r[3] for r in results][:2])
