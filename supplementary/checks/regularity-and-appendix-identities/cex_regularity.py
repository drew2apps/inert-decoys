"""Which regularity condition fails for the three-species counterexample (Prop. 21)?
2S0->S0+S2, 2S1->S0+S1, S0+S1->2S0, S0+S1->2S1, S2->S1, S1+S2->2S0. Rank 2, so p = lam^2 + p1 lam + p0,
p1 = -trace. Sample convex parameters (v in ker N positive, h positive) exactly in rationals."""
import sympy as sp, random
Y  = sp.Matrix([[2,0,0],[0,2,0],[1,1,0],[1,1,0],[0,0,1],[0,1,1]]).T
Yp = sp.Matrix([[1,0,1],[1,1,0],[2,0,0],[0,2,0],[0,1,0],[2,0,0]]).T
N = Yp - Y
K = N.nullspace(); print('dim ker', len(K))
random.seed(0); found = {'hopf_sign_change': None, 'fold_p1_le_0': None}
cnt = 0
for t in range(20000):
    co = [sp.Rational(random.randint(1, 60), random.randint(1, 60)) for _ in K]
    v = sum((c*k for c, k in zip(co, K)), sp.zeros(6, 1))
    if any(e <= 0 for e in v): continue
    h = [sp.Rational(random.randint(1, 60), random.randint(1, 60)) for _ in range(3)]
    J = N*sp.diag(*v)*Y.T*sp.diag(*h)
    p1 = -J.trace()
    lam = sp.Symbol('l'); p = sp.Poly(sp.cancel((lam*sp.eye(3)-J).det()/lam), lam); p0 = p.all_coeffs()[-1]
    cnt += 1
    if p1 < 0 and p0 > 0 and found['hopf_sign_change'] is None:
        found['hopf_sign_change'] = (list(map(str, v)), list(map(str, h)), str(p1), str(p0))
    if found['hopf_sign_change']: break
print('samples', cnt); print(found)
# sign census of (p1, p0)
import collections
random.seed(1); C = collections.Counter(); ex = {}
for t in range(20000):
    co = [sp.Rational(random.randint(1, 99), random.randint(1, 99)) for _ in K]
    v = sum((c*k for c, k in zip(co, K)), sp.zeros(6, 1))
    if any(e <= 0 for e in v): continue
    h = [sp.Rational(random.randint(1, 99), random.randint(1, 99)) for _ in range(3)]
    J = N*sp.diag(*v)*Y.T*sp.diag(*h)
    p1 = -J.trace(); lam = sp.Symbol('l')
    p0 = sp.Poly(sp.cancel((lam*sp.eye(3)-J).det()/lam), lam).all_coeffs()[-1]
    key = (sp.sign(p1), sp.sign(p0)); C[key] += 1; ex.setdefault(key, (list(map(str, v)), list(map(str, h))))
print(C); print({str(k): v for k, v in ex.items()})
