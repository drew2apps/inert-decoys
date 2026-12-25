"""Rank-2 regular switch S2 (conserves x1+x2+x3; non-autocatalytic; no boundary steady state except 0):
  X1+X2 -> 2X3 (k1), 2X1 -> X1+X2 (k2), 2X2 -> 2X3 (k3), X3 -> X1 (k4), 2X3 -> X2+X3 (k5)
k = (163/3509, 51/77198, 1/29, 39/77, 18/49), total 79/6: three positive steady states (stable, saddle, stable),
saddle at x = (11, 1, 7/6). Exact decoy witnesses on X2 and X3 built from the reactions of the extended network."""
import sympy as sp, json
lam = sp.Symbol('lam')
k = [sp.Rational(163,3509), sp.Rational(51,77198), sp.Rational(1,29), sp.Rational(39,77), sp.Rational(18,49)]
xs = [sp.Integer(11), sp.Integer(1), sp.Rational(7,6)]
def net(xd, X=None, kon=None, koff=None):
    x1,x2,x3 = xd[:3]
    r = [k[0]*x1*x2, k[1]*x1**2, k[2]*x2**2, k[3]*x3, k[4]*x3**2]
    f = [-r[0]-r[1]+r[3], -r[0]+r[1]-2*r[2]+r[4], 2*r[0]+2*r[2]-r[3]-r[4]]
    if X is None: return f
    z, xz = xd[3], xd[4]
    b = kon*xd[X]*z - koff*xz
    f[X] -= b
    return f + [-b, b]
out = {}
# check steady state
assert all(sp.simplify(e) == 0 for e in net(xs))
syms = sp.symbols('y1:6')
for X in (1, 2):
    # core reduced polys
    J = sp.Matrix(net(list(syms[:3]))).jacobian(syms[:3]).subs(dict(zip(syms[:3], xs)))
    p = sp.Poly(sp.cancel((lam*sp.eye(3)-J).det()/lam), lam); _, p1, p0 = p.all_coeffs()
    Jc = J.copy(); Jc.row_del(X); Jc.col_del(X)
    r = sp.Poly((lam*sp.eye(2)-Jc).det(), lam); _, r1, r0 = r.all_coeffs()
    W = sp.Symbol('W')
    ReN = sp.expand((p0-W)*(r0-W) + W*p1*r1); ImN = sp.expand(p1*(r0-W) - r1*(p0-W))
    # pick rational W inside the firing set: ReN<0 and ImN>0
    roots = sorted(float(c) for c in sp.Poly(ReN, W).real_roots() + sp.Poly(ImN, W).real_roots() if c > 0)
    cand = [sp.Rational(1, 10**6)] + [sp.nsimplify((roots[i]+roots[i+1])/2, rational=True, tolerance=1e-4) for i in range(len(roots)-1)]
    Wv = next(c for c in cand if ReN.subs(W, c) < 0 and ImN.subs(W, c) > 0)
    beta = -ReN.subs(W, Wv)/ImN.subs(W, Wv)
    mod2 = (r0-Wv)**2 + Wv*r1**2
    alpha = ImN.subs(W, Wv)/mod2*(beta**2 + Wv)
    # realise: kon = beta/(2 x_X), koff = beta - kon x_X, z = alpha/kon, xz = kon x_X z / koff
    kon = beta/(2*xs[X]); koff = beta - kon*xs[X]; z = alpha/kon; xz = kon*xs[X]*z/koff
    pt = xs + [z, xz]
    F = sp.Matrix(net(list(syms), X, kon, koff))
    assert all(sp.simplify(e) == 0 for e in F.subs(dict(zip(syms, pt))))
    JE = F.jacobian(syms).subs(dict(zip(syms, pt)))
    chi = sp.Poly(sp.expand((lam*sp.eye(5)-JE).det()), lam)
    q, rem = sp.div(chi, sp.Poly(lam**2*(lam**2 + Wv), lam))
    assert rem.is_zero, 'pair does not divide'
    # Q1 identity check
    Q1 = sp.Poly(sp.expand(lam*lam*((lam+beta)*p.as_expr() + alpha*r.as_expr())), lam)
    other = sp.Poly(q, lam).all_coeffs()   # degree 1: lam + c
    # transversality: d lam/d alpha at lam = i w for chi_red = (lam+beta) p + alpha r (reduced)
    w = sp.sqrt(Wv); il = sp.I*w
    G = (lam+beta)*p.as_expr() + alpha*r.as_expr()
    dl = -(r.as_expr().subs(lam, il))/(sp.diff(G, lam).subs(lam, il))
    tr = sp.nsimplify(sp.re(sp.expand(dl)))
    out[f'X{X+1}'] = {'w2': str(Wv), 'alpha': str(alpha), 'beta': str(beta), 'kon': str(kon), 'koff': str(koff),
                      'z': str(z), 'xz': str(xz), 'chi_equals_Q1': bool(sp.expand(chi.as_expr()-Q1.as_expr()) == 0),
                      'other_root': str(-other[-1]), 'Re_dlam_dalpha': float(sp.N(sp.re(dl))), 'r0': str(r0), 'p0': str(p0)}
print(json.dumps(out, indent=1)); json.dump(out, open('rank2_witness.json', 'w'), indent=1)
