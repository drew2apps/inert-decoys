"""Independent re-derivation of (H1)-(H5) for the two examples (independent code; no reuse of the study scripts).
Network: dual futile cycle, irreversible binding, k=(2,1,1,1/4,1/2,1/8,16,4)
  M+E->ME (k1), ME->Mp+E (k2), Mp+E->MpE (k3), MpE->Mpp+E (k4),
  Mpp+F->MppF (k5), MppF->Mp+F (k6), Mp+F->MpF (k7), MpF->M+F (k8)
Totals: substrate S = M+Mp+Mpp+ME+MpE+MppF+MpF, kinase K = E+ME+MpE, phosphatase P = F+MppF+MpF.
ex1: X=MpE, totals (85/4,16,6) -> decoy lowers S and K by u.  ex2: X=MpF, totals (25,8,15) -> lowers S and P by u."""
import sympy as sp, mpmath as mp, sys, json
from fractions import Fraction
mp.mp.dps = 50
sp_ = ['M','Mp','Mpp','E','F','ME','MpE','MppF','MpF']
k = [sp.Integer(2),1,1,sp.Rational(1,4),sp.Rational(1,2),sp.Rational(1,8),16,4]
k = [sp.nsimplify(t) for t in k]
R = [({'M':1,'E':1},{'ME':1}),({'ME':1},{'Mp':1,'E':1}),({'Mp':1,'E':1},{'MpE':1}),({'MpE':1},{'Mpp':1,'E':1}),
     ({'Mpp':1,'F':1},{'MppF':1}),({'MppF':1},{'Mp':1,'F':1}),({'Mp':1,'F':1},{'MpF':1}),({'MpF':1},{'M':1,'F':1})]
X = sp.symbols(sp_, positive=True); xs = dict(zip(sp_, X))
N = sp.zeros(9, 8); rates = []
for j,(l,r) in enumerate(R):
    for s,c in l.items(): N[sp_.index(s), j] -= c
    for s,c in r.items(): N[sp_.index(s), j] += c
    rates.append(k[j]*sp.Mul(*[xs[s]**c for s,c in l.items()]))
fvec = N*sp.Matrix(rates)
Jfull = fvec.jacobian(X)
lam = sp.Symbol('lam')
def p0r0(vals, Xname):
    J = Jfull.subs(vals)
    cp = sp.Poly((lam*sp.eye(9) - J).det(method='berkowitz'), lam)
    p0 = cp.coeff_monomial(lam**3)                 # 3 conservation laws
    i = sp_.index(Xname)
    JX = J.copy(); JX.row_del(i); JX.col_del(i)
    cr = sp.Poly((lam*sp.eye(8) - JX).det(method='berkowitz'), lam)
    r0 = cr.coeff_monomial(lam**2)
    p1 = cp.coeff_monomial(lam**4)
    return p0, r0, p1
# parametrise steady states myself: unknowns M..; solve steady state given (Mp=q, E, F) symbolically
q, Ev, Fv, xi = sp.symbols('q E F xi', positive=True)
aa = k[6]*q*Fv; bb = k[2]*q*Ev     # flux argument: v1=v2=v7=v8=aa, v3=..=v6=bb
full = dict(M=aa/(k[0]*Ev), Mp=q, Mpp=bb/(k[4]*Fv), E=Ev, F=Fv, ME=aa/k[1], MpE=bb/k[3], MppF=bb/k[5], MpF=aa/k[7])
res = [sp.simplify(e.subs({xs[s]: full[s] for s in sp_})) for e in fvec]
assert all(r_ == 0 for r_ in res), res
print('steady-state parametrisation (q,E,F):', full)
S = sum(full[s] for s in ['M','Mp','Mpp','ME','MpE','MppF','MpF']); K = full['E']+full['ME']+full['MpE']; P = full['F']+full['MppF']+full['MpF']

def analyse(ex):
    if ex == 1:
        Xn='MpE'; Tt=(sp.Rational(85,4),16,6); # c = (1,1,0): S-u, K-u, P fixed
        Esol = sp.solve(sp.Eq(full['MpE'], xi), Ev)[0]
        subsE = {Ev: Esol}
        Fsol = sp.solve(sp.Eq(P.subs(subsE), 6), Fv); Fsol = [f for f in Fsol]
        assert len(Fsol)==1; Fsol=Fsol[0]; sb = {Ev: Esol.subs(Fv, Fsol), Fv: Fsol}
        cons = sp.together((S - K).subs(subsE).subs(Fv, Fsol) - (Tt[0]-Tt[1]))
        U = sp.together(Tt[1] - K.subs(subsE).subs(Fv, Fsol))
    else:
        Xn='MpF'; Tt=(25,8,15)
        Fsol0 = sp.solve(sp.Eq(full['MpF'], xi), Fv)[0]
        Esol = sp.solve(sp.Eq(K.subs(Fv, Fsol0), 8), Ev); assert len(Esol)==1; Esol=Esol[0]
        sb = {Fv: Fsol0, Ev: Esol}
        cons = sp.together((S - P).subs(sb) - (Tt[0]-Tt[2]))
        U = sp.together(Tt[2] - P.subs(sb))
    Cn = sp.factor(sp.numer(cons))
    print('ex', ex, 'constraint numerator factored:', Cn)
    # drop positive factors (q, xi powers, constants)
    Cp = sp.Poly(sp.numer(cons), q)
    fl = sp.factor_list(sp.numer(cons))
    core = [f for f,m in fl[1] if f.has(q) and sp.Poly(f,q).degree()>=1]
    print('  q-dependent factors:', core)
    Cq = core[-1] if len(core)==1 else sp.Mul(*core)
    # domain of xi: positivity of E and F
    print('  E,F at clamp:', sp.simplify(sb[Ev]) if Ev in sb else Esol, sb.get(Fv))
    return Xn, Tt, sp.Poly(sp.expand(Cq), q), sp.simplify(U), sb
out = {}
for ex in tuple(int(t) for t in __import__('os').environ.get('INDEP_EX', '1,2').split(',')):
    Xn, Tt, Cq, U, sb = analyse(ex)
    ximax = 3 if ex==1 else 2
    # (G) number of positive q-roots, constant between roots of disc*lead*const in (0,ximax)
    disc = sp.discriminant(Cq.as_expr(), q); lc = Cq.LC(); c0 = Cq.eval(0) if False else Cq.as_expr().subs(q,0)
    crit = set()
    for pol in (disc, lc, c0):
        pol = sp.Poly(sp.expand(pol), xi)
        if pol.degree()>0:
            for r in pol.real_roots():
                if 0 < r < ximax: crit.add(r)
    crit = sorted(crit, key=lambda r: float(r))
    pts = [sp.Integer(0)] + crit + [sp.Integer(ximax)]
    counts = []
    for a,b in zip(pts[:-1], pts[1:]):
        m = sp.nsimplify((sp.Rational(str(sp.N(a,30)))+sp.Rational(str(sp.N(b,30))))/2)
        Pm = sp.Poly(Cq.as_expr().subs(xi, m), q)
        counts.append(Pm.count_roots(0, None) - (1 if Pm.eval(0)==0 else 0))
    # at the crit points themselves
    for r in crit:
        Pm = sp.Poly(Cq.as_expr().subs(xi, r), q)
        counts.append(('at', float(r), len([z for z in Pm.nroots(n=30) if abs(sp.im(z))<1e-25 and sp.re(z)>0])))
    print('ex', ex, 'positive-root counts on intervals between', [float(c) for c in crit], ':', counts)
    # positivity of E,F for the root: check E>0 iff xi<ximax
    # (M) critical points of u on S, eliminating xi (other order than the study)
    Ue = sp.numer(sp.together(U)); Ud = sp.denom(sp.together(U))
    Ce = Cq.as_expr()
    Nn = sp.numer(sp.together(sp.diff(U, xi)*sp.diff(Ce, q) - sp.diff(U, q)*sp.diff(Ce, xi)))
    Rq = sp.Poly(sp.resultant(Ce, Nn, xi), q)
    fac = sp.factor_list(Rq.as_expr())
    cands = []
    for f,m in fac[1]:
        fp = sp.Poly(f, q)
        if fp.degree()<1: continue
        for rr in fp.real_roots():
            if rr > 0: cands.append((rr, m, fp))
    found = []
    for rr, m, fp in cands:
        qv = mp.mpf(str(sp.N(rr, 45)))
        # xi values: roots of C(qv, xi) in (0, ximax) that also zero N
        Cx = sp.Poly(Ce.subs(q, sp.Float(str(qv), 45)), xi)
        for z in Cx.nroots(n=40, maxsteps=200):
            if abs(sp.im(z)) > 1e-20: continue
            z = sp.re(z)
            if not (0 < z < ximax): continue
            nv = Nn.subs({q: sp.Float(str(qv),45), xi: sp.Float(z,45)})
            if abs(nv) < 1e-15:
                found.append(dict(q=float(qv), xi=float(z), mult=m))
    print('ex', ex, 'critical points of u on S (q>0, xi in range):', found)
    # check they are on the admissible branch: unique positive root at that xi already by (G)
    def qroot(xv):
        Pm = sp.Poly(Ce.subs(xi, xv), q)
        rs = [r for r in Pm.real_roots() if r > 0]; assert len(rs)==1
        return rs[0]
    Uf = sp.lambdify((q, xi), U, 'mpmath')
    def uval(xv):
        return Uf(mp.mpf(str(sp.N(qroot(xv), 45))), mp.mpf(str(sp.N(xv,45))))
    # refine crit xi by mp.findroot on N along branch
    folds = []
    for c in found:
        z = mp.findroot(lambda X_: mp.mpf(sp.N(Nn.subs({xi: sp.Float(str(X_),45), q: sp.Float(str(mp.findroot(lambda Q_: sp.N(Ce.subs({xi: sp.Float(str(X_),45), q: sp.Float(str(Q_),45)}),45), c['q'])),45)}),45)), c['xi'])
        folds.append(z)
    folds = sorted(folds)
    # signs of du/dxi on the 3 arcs, at rational sample points, via exact sign of N/(C_q) at the root
    def sgn_du(xv):
        xv = sp.nsimplify(xv); qv = qroot(xv)
        nn = sp.N(Nn.subs({xi: xv}).subs(q, qv), 40); cq = sp.N(sp.diff(Ce, q).subs({xi: xv}).subs(q, qv), 40)
        # du/dxi = U_xi - U_q C_xi/C_q = N/(C_q * denominators): compute directly numerically with mpmath for sign
        h = mp.mpf('1e-20')
        return mp.sign(uval(sp.Rational(str(mp.nstr(xv,30))) + sp.Rational(1,10**20)) - uval(sp.Rational(str(mp.nstr(xv,30))) - sp.Rational(1,10**20)))
    x1, x2 = folds
    u1, u2 = uval(sp.Rational(mp.nstr(x1, 40))), uval(sp.Rational(mp.nstr(x2, 40)))
    probes = [x1/2, (x1+x2)/2, (x2+ximax)/2]
    sg = [int(sgn_du(sp.Rational(mp.nstr(p_,30)))) for p_ in probes]
    uleft = uval(sp.Rational(1,100)); uright = uval(sp.Rational(ximax*100-1,100))
    print('ex', ex, 'folds xi', mp.nstr(x1,15), mp.nstr(x2,15), ' u', mp.nstr(u1,15), mp.nstr(u2,15), ' du/dxi signs', sg,
          ' u(0.01)=', mp.nstr(uleft,8), ' u(ximax-0.01)=', mp.nstr(uright,8))
    zmin = (x2 - x1)/(x2/u2 - x1/u1)
    print('ex', ex, 'window nonempty for Z >', mp.nstr(zmin, 12))
    # p0, r0, p1 along S at sample points and folds; check du/dxi = -p0/r0
    def state(xv):
        xv = sp.nsimplify(xv); qv = qroot(xv)
        vals = {}
        for s_ in sp_:
            e_ = full[s_].subs(sb) if s_ not in ('E','F') else sb.get(Ev if s_=='E' else Fv, None)
            if e_ is None: e_ = (Ev if s_=='E' else Fv).subs(sb)
            vals[xs[s_]] = sp.N(sp.sympify(e_).subs({xi: xv}).subs(q, qv), 40)
        return vals
    rows = []
    for xv in [mp.mpf(t)*ximax/20 for t in range(1, 20)] + [x1, x2]:
        xr = sp.Rational(mp.nstr(xv, 30))
        vals = state(xr)
        assert all(v_ > 0 for v_ in vals.values()), 'nonpositive species'
        p0, r0, p1 = p0r0(vals, Xn)
        dd = (uval(xr + sp.Rational(1,10**15)) - uval(xr - sp.Rational(1,10**15)))/(2*mp.mpf(10)**-15)
        rows.append((float(xv), float(p0), float(r0), float(p1), float(dd), float(-p0/r0)))
    print('ex', ex, ' xi, p0, r0, p1, du/dxi (FD), -p0/r0:')
    for r_ in rows: print('   %.6f  %+.6e  %+.6e  %+.6e  %+.8e  %+.8e' % r_)
    out[ex] = dict(xi1=mp.nstr(x1,20), xi2=mp.nstr(x2,20), u1=mp.nstr(u1,20), u2=mp.nstr(u2,20), Zmin=mp.nstr(zmin,15), signs=sg,
                   counts=str(counts), crit=found)
json.dump(out, open(__import__('os').environ.get('INDEP_OUT', 'indep_H.json'),'w'), indent=1)
