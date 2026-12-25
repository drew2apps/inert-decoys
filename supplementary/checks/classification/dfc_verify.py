import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from exact_tools import fires_exact, nR, lam, RI, sample_points
names = ['M','Mp','Mpp','E','F','ME','MpE','MppF','MpF']
R = [({'M':1,'E':1},{'ME':1}),({'ME':1},{'Mp':1,'E':1}),({'Mp':1,'E':1},{'MpE':1}),({'MpE':1},{'Mpp':1,'E':1}),
     ({'Mpp':1,'F':1},{'MppF':1}),({'MppF':1},{'Mp':1,'F':1}),({'Mp':1,'F':1},{'MpF':1}),({'MpF':1},{'M':1,'F':1})]
n, m = 9, 8
N = sp.zeros(n, m); Y = sp.zeros(m, n)
for j, (a, b) in enumerate(R):
    for s_, c in a.items(): N[names.index(s_), j] -= c; Y[j, names.index(s_)] = c
    for s_, c in b.items(): N[names.index(s_), j] += c
d = json.load(open(sys.argv[1]))
for X, x, mg in d['fire']:
    vals = [sp.nsimplify(sp.exp(sp.Float(z, 20)).evalf(20), rational=True, tolerance=1e-6) for z in x]
    a, b = vals[0], vals[1]; h = vals[2:]
    v = [a, a, b, b, b, b, a, a]
    M0 = N*sp.diag(*v)*Y
    p = M0*sp.diag(*h); p = p.charpoly(lam).all_coeffs()[:7]
    h2 = list(h); h2[X] = 0; r = (M0*sp.diag(*h2)).charpoly(lam).all_coeffs()[:7]
    f = fires_exact(p, r)
    print(names[X], 'float margin', mg, 'exact p0', sp.N(p[-1], 5), 'r0', sp.N(r[-1], 5), 'nR(p)', nR(p), 'nR(r)', nR(r), 'FIRES exactly:', f)
    if f:
        Rq, Iq = RI(p, r)
        for u0 in sample_points([Rq, Iq]):
            if Rq.eval(u0) < 0 and Iq.eval(u0) > 0:
                print('  witness omega^2 =', float(u0)); break
        print('  a,b =', a, b); print('  h =', h)
        json.dump(dict(X=names[X], a=str(a), b=str(b), h=[str(z) for z in h], p=[str(z) for z in p], r=[str(z) for z in r], omega2=str(u0)), open('dfc_counterexample.json', 'w'), indent=1)
