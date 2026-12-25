"""Exact example (rank 2, non-autocatalytic, conserves x1+x2+x3):
  X1->X3 (k1), X1+X3->2X2 (k2), 2X2->X1+X2 (k3), X2->X3 (k4).
Built from convex parameters: rational x, v in ker N with p0<0 (a saddle), k = v/x^y. Then all positive steady states
in the class are found exactly, stability decided by (p1, p0), and at the saddle each species' decoy is tested with
the exact quadrant criterion (Re(p conj r) < 0 and Im(p conj r)/w > 0 for some w>0; sign changes by root isolation)."""
import sympy as sp, random, json, sys
x1,x2,x3,lam,W = sp.symbols('x1 x2 x3 lam W')
X = [x1,x2,x3]
NETS = json.load(open('rank2_nets.json'))
NET = NETS[int(sys.argv[2]) if len(sys.argv) > 2 else 0]
Y  = sp.Matrix([r[0] for r in NET]).T
Yp = sp.Matrix([r[1] for r in NET]).T
N = Yp - Y
def rates_vec(k, x):
    return sp.Matrix([k[j]*sp.prod([x[i]**Y[i,j] for i in range(3)]) for j in range(Y.shape[1])])
assert all((N[i,j]*Y[i,j]) <= 0 for i in range(3) for j in range(Y.shape[1])), 'autocatalytic'
K = N.nullspace()
random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
M = Y.shape[1]; ks = sp.symbols(f'k1:{M+1}')
F = N*rates_vec(ks, X)
JF = F.jacobian(X)
def redpoly(J):
    return sp.Poly(sp.expand((lam*sp.eye(3)-J).det()/lam), lam)
for trial in range(5000):
    xv = [sp.Rational(random.randint(1,30), random.randint(1,30)) for _ in range(3)]
    co = [sp.Rational(random.randint(1,30), random.randint(1,30)) for _ in range(len(K))]
    v = sum((c_*K_ for c_, K_ in zip(co, K)), sp.zeros(M,1))
    if any(vi <= 0 for vi in v): continue
    kv = [v[j]/sp.prod([xv[i]**Y[i,j] for i in range(3)]) for j in range(M)]
    J = JF.subs(dict(zip(ks,kv))).subs(dict(zip(X,xv)))
    p = redpoly(J); p1, p0 = p.all_coeffs()[1:]
    if p0 < 0: break
else:
    sys.exit('no saddle')
Tv = sum(xv)
sub = dict(zip(ks, kv))
eqs = [sp.together(F[0].subs(sub)), sp.together(F[1].subs(sub)), x1+x2+x3-Tv]
eqs = [sp.numer(e) for e in eqs]
G = sp.groebner(eqs, x1, x2, x3, order='lex')
up = sp.Poly(G.exprs[-1], x3)
states = []
for r in up.real_roots():
    if r <= 0: continue
    s = sp.solve([g.subs(x3, r) for g in G.exprs[:-1]], [x1, x2], dict=True)
    for d in s:
        A, B = d[x1], d[x2]
        if sp.N(A) > 0 and sp.N(B) > 0: states.append([A, B, r])
res = {'reactions': NET, 'k': [str(c) for c in kv], 'total': str(Tv),
       'saddle_x': [str(c) for c in xv], 'n_positive_states': len(states), 'states': []}
for st in states:
    J = JF.subs(sub).subs(dict(zip(X, st)))
    p = redpoly(J); p1, p0 = [sp.nsimplify(c) for c in p.all_coeffs()[1:]]
    ent = {'x_float': [float(sp.N(c, 15)) for c in st], 'p1': float(sp.N(p1)), 'p0': float(sp.N(p0)),
           'trace': float(sp.N(J.trace())), 'type': 'stable' if (p0 > 0 and p1 > 0) else 'saddle' if p0 < 0 else 'other'}
    res['states'].append(ent)
# decoy test at the exact saddle
J = JF.subs(sub).subs(dict(zip(X, xv)))
p = redpoly(J); p1, p0 = p.all_coeffs()[1:]
res['saddle'] = {'p0': str(p0), 'p1': str(p1), 'decoys': {}}
for i in range(3):
    Jc = J.copy(); Jc.row_del(i); Jc.col_del(i)
    r = sp.Poly(sp.expand((lam*sp.eye(2)-Jc).det()), lam); r1, r0 = r.all_coeffs()[1:]
    ReN = sp.expand((-W+p0)*(-W+r0) + W*p1*r1)          # Re p(iw) conj r(iw), W = w^2
    ImN = sp.expand(p1*(-W+r0) - r1*(-W+p0))           # Im p(iw) conj r(iw) / w
    crit = sorted({sp.Integer(0)} | {c for c in sp.Poly(ReN, W).real_roots() if c > 0} | {c for c in sp.Poly(ImN, W).real_roots() if c > 0})
    test = [(crit[j] + crit[j+1])/2 for j in range(len(crit)-1)] + [crit[-1] + 1]
    wit = None
    for q in test:
        if ReN.subs(W, q) < 0 and ImN.subs(W, q) > 0: wit = q; break
    ent = {'r0': str(r0), 'r1': str(r1), 'fires': wit is not None}
    if wit is not None:
        Phi = ((-wit+p0) + sp.I*sp.sqrt(wit)*p1)/((-wit+r0) + sp.I*sp.sqrt(wit)*r1)
        ent['witness_w2'] = str(wit)
    res['saddle']['decoys'][str(X[i])] = ent
print(json.dumps(res, indent=1))
json.dump(res, open(f'rank2_example_{sys.argv[2] if len(sys.argv)>2 else 0}.json', 'w'), indent=1)
