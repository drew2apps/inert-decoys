"""Computer-assisted certification of the critical manifold, folds, normal hyperbolicity, slow flow and the
singular period for the slow-binder example (DFC + inert decoy on MpE; see model.py).
All statements are proved with exact polynomial algebra (sympy/FLINT) and ball arithmetic (Arb, python-flint).
Run: python3 -I cert_manifold.py   (writes cert_manifold.json; ~1-2 min)"""
import sys, os, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from model import *
import flint
from flint import arb, fmpz_poly
flint.ctx.prec = 256
T0clock = time.time()
OUT = {}
def check(cond, msg):
    if not cond: raise SystemExit('CERTIFICATION FAILED: ' + msg)
# ---------- compile exact expressions to arb functions (all non-integer coefficients must be dyadic) ----------
def dyadic_ok(e):
    return all(r.q & (r.q - 1) == 0 for r in e.atoms(sp.Rational) if not r.is_Integer)
def compile_(e, vars_):
    e = sp.expand(e); assert dyadic_ok(e), e
    src = str(e)
    names_ = [str(v) for v in vars_]
    return eval('lambda ' + ','.join(names_) + ': ' + src)
Pe = P.as_expr()
Pf = compile_(Pe, [q, E]); Pq = compile_(sp.diff(Pe, q), [q, E]); PE = compile_(sp.diff(Pe, E), [q, E])
PEE = compile_(sp.diff(Pe, E, 2), [q, E]); PqE = compile_(sp.diff(Pe, q, E), [q, E]); Pqq = compile_(sp.diff(Pe, q, 2), [q, E])
# u on S: u = 16 - E - 16 q F - 4 q E with F = (6-8qE)/(1+4q)
def Ff(qv, Ev): return (6 - 8*qv*Ev)/(1 + 4*qv)
def uf(qv, Ev): return 16 - Ev - 16*qv*Ff(qv, Ev) - 4*qv*Ev
Usym = 16 - E - 16*q*Fq - 4*q*E
Uq_s, UE_s = sp.diff(Usym, q), sp.diff(Usym, E)
Uq = lambda a, b: ev_r(Uq_s, a, b); UE = lambda a, b: ev_r(UE_s, a, b)
def ev_r(e, a, b):
    from arbtools import ev
    return ev(e, {'q': a, 'E': b})
Uqq_s, UqE_s, UEE_s = sp.diff(Usym, q, 2), sp.diff(Usym, q, E), sp.diff(Usym, E, 2)
def conc(qv, Ev):
    Fv = Ff(qv, Ev)
    return dict(M=8*qv*Fv/Ev, Mp=qv, Mpp=2*qv*Ev/Fv, E=Ev, F=Fv, ME=16*qv*Fv, MpE=4*qv*Ev, MppF=8*qv*Ev, MpF=4*qv*Fv)
xs = sp.symbols(' '.join('x_' + s for s in names), positive=True)
coef_src = open(os.path.join(HERE, 'charcoeffs.txt')).read().split('\n')
acoef = [compile_(sp.sympify(c, locals={str(v): v for v in xs}), xs) for c in coef_src]
def a_of(qv, Ev):
    c = conc(qv, Ev); xv = [c[s] for s in names]
    return [f(*xv) for f in acoef]
KONa, KOFFa = arb(1)/148, arb(1)/74
def g_of(qv, Ev):
    u = uf(qv, Ev); return KONa*conc(qv, Ev)['MpE']*(16 - u) - KOFFa*u
def hurwitz_ok(a, an_positive_known=False):
    """Lienard-Chipart for monic degree-len(a) polynomial with coefficient balls a[0..n-1] (a1..an): all roots Re<0."""
    n = len(a); c = [arb(1)] + list(a)
    def H(kk):
        M = [[(c[2*j - i + 1] if 0 <= 2*j - i + 1 <= n else arb(0)) for j in range(kk)] for i in range(kk)]
        return det(M)
    cs = a[n - 1::-2]
    ok = all(x > 0 for x in (cs[1:] if an_positive_known else cs))        # a_n, a_{n-2}, ...
    ok = ok and all(H(kk) > 0 for kk in range(n - 1, 0, -2))
    return ok
def det(M):
    n = len(M)
    if n == 1: return M[0][0]
    if n == 2: return M[0][0]*M[1][1] - M[0][1]*M[1][0]
    s = arb(0)
    for j in range(n):
        if M[0][j].is_zero(): continue
        minor = [row[:j] + row[j+1:] for row in M[1:]]
        s += (-1)**j*M[0][j]*det(minor)
    return s
# ---------- 1. all critical points of u on S (exact resultant) ----------
Jsym = sp.numer(sp.together(sp.diff(Usym, q)*sp.diff(Pe, E) - sp.diff(Usym, E)*sp.diff(Pe, q)))
Res = sp.Poly(sp.resultant(Pe, sp.expand(Jsym), E), q)
crit = []
def E_roots_exact(q0):
    """q0 rational: all real roots of P(q0,E) exactly (sympy real_roots), as arb balls (exact if rational)."""
    out = []
    for rr in sp.Poly(Pe.subs(q, q0), E).real_roots():
        if rr.is_Rational: out.append(arb(int(rr.p))/int(rr.q))
        else:
            lo, hi = rr.interval.a, rr.interval.b
            while hi - lo > sp.Rational(1, 10**40): rr = rr.refine(); lo, hi = rr.interval.a, rr.interval.b
            out.append((arb(int(lo.p))/int(lo.q) + arb(int(hi.p))/int(hi.q))/2 + arb(0, float(hi - lo)))
    return sorted(set(out), key=lambda b: float(b.mid()))
def E_roots_at(qb):
    """All real roots of the cubic P(q,E) in E for q in the ball qb, each with a unique-root certificate;
    completeness via the number of certified distinct real roots or a negative discriminant."""
    import numpy as np
    cf = [Pf(qb, arb(0))]  # coefficients by sampling are not exact; use the monomial dictionary
    d = P.as_dict(); co = [arb(0)]*4
    for (i, j), cc in d.items(): co[j] += int(cc)*qb**i
    deg = 3
    if co[3].contains(0):
        check(co[3].is_zero() or (qb - arb(1)/4).is_zero() or abs(float((qb*4 - 1).mid())) < 1e-60, 'leading coefficient')
        qb = arb(1)/4; co = [arb(0)]*4
        for (i, j), cc in d.items(): co[j] += int(cc)*qb**i
        deg = 2
    num = np.roots([float(co[j].mid()) for j in range(deg, -1, -1)])
    out = []
    for z in num:
        if abs(z.imag) > 1e-8*max(1, abs(z)): continue
        x = arb(z.real); X = x + arb(0, 1e-6*max(1, abs(z.real)))
        r = newton_E(qb, X)
        check(r is not None, 'E root isolation at q=%s' % qb.str(10))
        out.append(r)
    if deg == 2 and len(out) < 2:
        disc = co[1]**2 - 4*co[2]*co[0]
        check(len(out) == 0 and disc < 0, 'quadratic root count')
    if deg == 3 and len(out) < 3:
        a, b, c, dd = co[3], co[2], co[1], co[0]
        disc = 18*a*b*c*dd - 4*b**3*dd + b**2*c**2 - 4*a*c**3 - 27*a**2*dd**2
        check(len(out) == 1 and disc < 0, 'cubic root count at q=%s' % qb.str(10))
    return out
def newton_E(qb, X):
    ok = False
    for _ in range(60):
        m = arb(X.mid()); d = PE(qb, X)
        if d.contains(0): return None
        qm = arb(qb.mid())
        pv = Pf(qm, m) + Pq(qb, m)*(qb - qm) if qb.rad() > 0 else Pf(qb, m)   # centred form in q
        N = m - pv/d
        if N.lower() > X.lower() and N.upper() < X.upper():
            ok = True
            if N.rad() > 0.5*X.rad(): X = N; break
            X = N
        else:
            if not N.overlaps(X): return None
            X = N.intersection(X)
    return X if ok else None
admissible = []
for fct, mult in sp.factor_list(Res.as_expr())[1]:
    fp = sp.Poly(fct, q)
    if fp.degree() < 1: continue
    for r, m in fmpz_poly([int(c) for c in fp.all_coeffs()[::-1]]).complex_roots():
        if not r.imag.contains(0): continue
        qr = r.real
        if qr < 0: continue
        if qr.contains(0):
            check(fp.as_expr().subs(q, 0) == 0, 'root straddles 0'); continue
        check(qr > 0, 'root straddles 0')
        for Er in E_roots_at(qr):
            Fv = Ff(qr, Er)
            if Er < 0 or Fv < 0: continue
            check(Er > 0 and Fv > 0, 'sign of E or F undecided')
            jv = ev_r(Jsym, qr, Er)
            admissible.append(dict(q=qr, E=Er, jzero=jv.contains(0), deg=fp.degree()))
# certify the zero / nonzero status by 2D Krawczyk on (P, Jsym) for the candidates
J1 = compile_(Jsym, [q, E]); J1q = compile_(sp.diff(Jsym, q), [q, E]); J1E = compile_(sp.diff(Jsym, E), [q, E])
def krawczyk2(F1, F1q, F1E, F2, F2q, F2E, qc, Ec, r0):
    import numpy as np
    Q = arb(qc) + arb(0, r0); EE = arb(Ec) + arb(0, r0)
    for it in range(30):
        mq, mE = arb(Q.mid()), arb(EE.mid())
        A = np.array([[float(F1q(mq, mE).mid()), float(F1E(mq, mE).mid())], [float(F2q(mq, mE).mid()), float(F2E(mq, mE).mid())]])
        Y = np.linalg.inv(A); Y = [[arb(Y[0, 0]), arb(Y[0, 1])], [arb(Y[1, 0]), arb(Y[1, 1])]]
        f = [F1(mq, mE), F2(mq, mE)]
        D = [[F1q(Q, EE), F1E(Q, EE)], [F2q(Q, EE), F2E(Q, EE)]]
        dx = [Q - mq, EE - mE]
        K = []
        for i in range(2):
            s = (mq if i == 0 else mE) - (Y[i][0]*f[0] + Y[i][1]*f[1])
            for j in range(2):
                cij = (1 if i == j else 0) - (Y[i][0]*D[0][j] + Y[i][1]*D[1][j])
                s += cij*dx[j]
            K.append(s)
        inside = all(K[i].lower() > [Q, EE][i].lower() and K[i].upper() < [Q, EE][i].upper() for i in range(2))
        if inside and it > 3: return K
        Q, EE = (K[0].intersection(Q) if K[0].overlaps(Q) else K[0]), (K[1].intersection(EE) if K[1].overlaps(EE) else K[1])
        if inside: Q, EE = K
    return None
folds = []
for c in admissible:
    if c['jzero']:
        K = krawczyk2(Pf, Pq, PE, J1, J1q, J1E, float(c['q'].mid()), float(c['E'].mid()), 1e-12)
        check(K is not None, 'Krawczyk at fold candidate')
        folds.append(K)
    else:
        pass   # J != 0 there: not a critical point of u
check(len(folds) == 2, 'expected exactly two folds, got %d' % len(folds))
fold_rec = []
for (Qb, Eb) in folds:
    u = uf(Qb, Eb)
    # second derivative of u along S (Lagrange): lam = U_E/P_E; t = (-P_E, P_q)
    lam = ev_r(UE_s, Qb, Eb)/PE(Qb, Eb)
    Hqq = ev_r(Uqq_s, Qb, Eb) - lam*Pqq(Qb, Eb); HqE = ev_r(UqE_s, Qb, Eb) - lam*PqE(Qb, Eb); HEE = ev_r(UEE_s, Qb, Eb) - lam*PEE(Qb, Eb)
    t1, t2 = -PE(Qb, Eb), Pq(Qb, Eb)
    d2 = Hqq*t1*t1 + 2*HqE*t1*t2 + HEE*t2*t2
    check(not d2.contains(0), 'fold quadratic')
    a = a_of(Qb, Eb)
    check(a[4] > 0, 'a5 > 0 at fold (simple zero eigenvalue)')
    check(hurwitz_ok(a[:5]), 'other five eigenvalues in Re<0 at fold')
    g = g_of(Qb, Eb)
    check(not g.contains(0), 'g != 0 at fold')
    c = conc(Qb, Eb)
    fold_rec.append(dict(q=Qb.str(30), E=Eb.str(30), u=u.str(25), Mpp=c['Mpp'].str(15), d2u=d2.str(8),
                         a5=a[4].str(8), a6=a[5].str(8), g=g.str(10), nonfold_E_roots_excluded=True))
# GSPT fold conditions in the reduced coordinates y = (Mp,Mpp,ME,MpE,MppF,MpF) of the layer problem (fastsys.py):
# with A = adj(D_y f) (rank one at a simple zero eigenvalue: A = c v w^T), require A f_u != 0 (i.e. w.f_u != 0)
# and w.D^2f(v,v) != 0 with v a nonzero column and w a nonzero row of A.
import fastsys
def gspt_fold(Qb, Eb):
    c = conc(Qb, Eb); y = [c[s] for s in ['Mp', 'Mpp', 'ME', 'MpE', 'MppF', 'MpF']]; u = uf(Qb, Eb)
    Jm = fastsys.jac(y, u); fu = fastsys.dfdu(y, u)
    n6 = 6
    A = [[None]*n6 for _ in range(n6)]
    for i in range(n6):
        for j in range(n6):
            minor = [[Jm[r][cc] for cc in range(n6) if cc != i] for r in range(n6) if r != j]
            A[i][j] = (-1)**(i + j)*det(minor)
    Afu = [sum((A[i][j]*fu[j] for j in range(n6)), arb(0)) for i in range(n6)]
    check(any(not x.contains(0) for x in Afu), 'w.f_u != 0 at fold')
    jcol = next(j for j in range(n6) if any(not A[i][j].contains(0) for i in range(n6)))
    irow = next(i for i in range(n6) if any(not A[i][j].contains(0) for j in range(n6)))
    v = [A[i][jcol] for i in range(n6)]; w = A[irow]
    f0 = fastsys.fast(y, u); fp_ = fastsys.fast([y[i] + v[i] for i in range(n6)], u); fm_ = fastsys.fast([y[i] - v[i] for i in range(n6)], u)
    D2 = [fp_[i] + fm_[i] - 2*f0[i] for i in range(n6)]
    wD2 = sum((w[i]*D2[i] for i in range(n6)), arb(0))
    check(not wD2.contains(0), 'w.D2f(v,v) != 0 at fold')
    return max(Afu, key=lambda x: float(abs(x).mid())).str(6), wD2.str(6), max(abs(float(x.mid())) for x in f0)
for d_, (Qb, Eb) in zip(fold_rec, folds):
    wfu, wd2, res = gspt_fold(Qb, Eb)
    d_.update(adj_fu=wfu, w_D2f_vv=wd2)
fold_rec.sort(key=lambda d: arb(d['u']).mid())
OUT['folds'] = fold_rec
OUT['critical_points_admissible'] = len(admissible)
print('folds:', [(d['u'], d['Mpp'], d['g']) for d in fold_rec])
uB, uA = [arb(d['u']) for d in fold_rec]
# ---------- 2. a6 = 0 and g = 0 on S (exact resultants) ----------
A6sym = sp.numer(sp.together(sp.sympify(coef_src[5], locals={str(v): v for v in xs}).subs({xs[i]: state()[s] for i, s in enumerate(names)})))
def zeros_on_S(num):
    Rz = sp.Poly(sp.resultant(Pe, sp.expand(num), E), q)
    pts = []
    for fct, mult in sp.factor_list(Rz.as_expr())[1]:
        fp = sp.Poly(fct, q)
        if fp.degree() < 1: continue
        for r, m in fmpz_poly([int(c) for c in fp.all_coeffs()[::-1]]).complex_roots():
            if not r.imag.contains(0) or r.real < 0: continue
            if r.real.contains(0):
                check(fp.as_expr().subs(q, 0) == 0, 'q root straddles 0')
                continue   # exact root q = 0 (not in the positive orthant)
            check(r.real > 0, 'q root straddles 0')
            if fp.degree() == 1:
                q0 = sp.solve(fct, q)[0]; qr_ = arb(int(q0.p))/int(q0.q); Elist = E_roots_exact(q0)
            else:
                qr_ = r.real; Elist = E_roots_at(qr_)
            for Er in Elist:
                Fv = Ff(qr_, Er)
                if Er < 0 or Fv < 0: continue
                check(Er > 0 and Fv > 0, 'sign')
                if ev_r(num, qr_, Er).contains(0):
                    pts.append((qr_, Er, fct))
    return pts
z6 = zeros_on_S(A6sym)
# each zero of a6 on S is one of the two certified folds: its q-factor divides the fold resultant exactly (so q is a
# critical-point candidate with the same isolating ball), and at that q each E-ball holds exactly one root of P(q, .),
# so overlap of the E-balls identifies the point
check(len(z6) == 2, 'a6 has exactly two zeros on S')
for (Qz, Ez, fz) in z6:
    check(sp.rem(Res, sp.Poly(fz, q)).is_zero, 'a6-zero q-factor divides the fold resultant')
    check(sum(1 for (Qf, Ef) in folds if Qz.overlaps(Qf) and Ez.overlaps(Ef)) == 1, 'a6-zero matches exactly one fold')
Gsym = sp.numer(sp.together(KON*state()['MpE']*(ZT - Usym) - KOFF*Usym))
zg = zeros_on_S(Gsym)
gz = []
for (Qr, Er, _f) in zg:
    a = a_of(Qr, Er); gz.append(dict(q=Qr.str(20), u=uf(Qr, Er).str(15), a6=a[5].str(8)))
    check(a[5] < 0, 'zero of g not on the middle (saddle) branch')
OUT['g_zeros_on_S'] = gz
print('g zeros on S (all with a6<0):', [d['u'] for d in gz])
# ---------- 3. steady-state counts at sample totals (u fixed) ----------
uu = sp.symbols('uu')
Esol = sp.solve(sp.numer(sp.together(Usym - uu)), E)[0]
counts = {}
for us in [sp.Rational(1), sp.Rational(5), sp.Rational(13, 2), sp.Rational(7), sp.Rational(8), sp.Rational(17, 2), sp.Rational(9), sp.Rational(12), sp.Rational(31, 2)]:
    num = sp.Poly(sp.numer(sp.together(Pe.subs(E, Esol.subs(uu, us)))), q)
    cnt = 0
    for fct, m in sp.factor_list(num.as_expr())[1]:
        fp = sp.Poly(fct, q)
        if fp.degree() < 1: continue
        for r, mm in fmpz_poly([int(c) for c in fp.all_coeffs()[::-1]]).complex_roots():
            if not r.imag.contains(0) or r.real < 0: continue
            Ev = ev_r(Esol.subs(uu, us), r.real, arb(0)); Fv = Ff(r.real, Ev)
            check(not Ev.contains(0) and not Fv.contains(0), 'sign undecided in count')
            if Ev > 0 and Fv > 0: cnt += 1
    counts[str(us)] = cnt
print('positive steady states at u =', counts)
OUT['steady_state_counts'] = counts
check(all(counts[k_] == (3 if arb(sp.Rational(k_).p)/sp.Rational(k_).q > uB and arb(sp.Rational(k_).p)/sp.Rational(k_).q < uA else 1) for k_ in counts), 'S-shape counts')
# ---------- 4. outer arcs: Hurwitz stability, slow-flow sign, T0 enclosure ----------
WID=[]
def arc(q_start, E_start, q_stop, nbox, label, gsign, u_target):
    """Trace the arc E(q) of S from a fold (q_start,E_start) toward q_stop by overlapping q-boxes; certify Hurwitz
    stability (a6 > 0 off the fold) and sign of g on every box; accumulate a rigorous enclosure of int du/g."""
    qs = [arb(q_start) + (arb(q_stop) - arb(q_start))*i/nbox for i in range(nbox + 1)]
    Eprev = E_start; integral = arb(0); reached = False; first = True; interior_checked = [False]
    for i in range(nbox):
        lo, hi = qs[i], qs[i + 1]
        Qb = arb((lo + hi).mid()/2) + arb(0, float(abs((hi - lo).mid()))/2 + 1e-40)
        Qb = Qb.union(lo).union(hi)
        X = Eprev.union(Eprev) + arb(0, max(1e-6, 4*abs(float(Eprev.rad())) + abs(float(PqE_slope(Qb, Eprev)))*float(Qb.rad())*3))
        Eb = newton_E(Qb, X)
        check(Eb is not None, '%s: E(q) isolation box %d' % (label, i))
        # endpoint enclosure for continuation (point evaluation at hi)
        Eprev = newton_E(hi, Eb + arb(0, float(Eb.rad())))
        check(Eprev is not None, '%s endpoint %d' % (label, i))
        a = a_of(Qb, Eb)
        if first:
            # box containing the fold: at the fold the quintic factor is Hurwitz (checked with the fold data);
            # off the fold a6 > 0 (exact zero set) and the remaining Lienard-Chipart conditions hold on the box
            check(hurwitz_ok(a, an_positive_known=True), '%s: Hurwitz on the fold box' % label)
            first = False
        else:
            # a6 > 0 on the open arc: a6 vanishes on S only at the two folds (exact, step 2) and is positive at the
            # certified interior point checked below; the other Lienard-Chipart conditions are checked on the box
            check(hurwitz_ok(a, an_positive_known=True), '%s: Hurwitz on box %d (q=%s)' % (label, i, Qb.str(8)))
            if not interior_checked[0] and i >= 10 and a[5] > 0: interior_checked[0] = True
        g = g_of(Qb, Eb)
        check(g > 0 if gsign > 0 else g < 0, '%s: sign of g on box %d' % (label, i))
        dudq = ev_r(Uq_s, Qb, Eb) + ev_r(UE_s, Qb, Eb)*(-Pq(Qb, Eb)/PE(Qb, Eb))
        contrib = dudq/g*(hi - lo)
        WID.append((i, float(contrib.rad())))
        integral += contrib
        u_hi = uf(hi, Eprev)
        if (u_hi < u_target) if gsign > 0 else (u_hi > u_target):
            # last box overshoots the other fold value: replace its contribution by the hull of [0, contrib]
            integral = integral - contrib + contrib.union(arb(0))
            reached = True; break
        check(not ((u_hi.lower() < u_target.upper()) and (u_hi.upper() > u_target.lower())), 'u at box end undecided')
    check(reached, '%s did not reach the other fold value' % label)
    check(interior_checked[0], '%s: a6 > 0 certified at an interior box' % label)
    return integral, i + 1
def PqE_slope(Qb, Eb):
    return -Pq(Qb, Eb)/PE(Qb, Eb) if not PE(Qb, Eb).contains(0) else arb(10)
fA = [d for d in fold_rec if arb(d['u']) > 8][0]; fB = [d for d in fold_rec if arb(d['u']) < 8][0]
# high arc: from fold A (u max) with decreasing q until u < uB ; low arc: from fold B with decreasing q until u > uA
OUT['arcs'] = {}
NBOX = int(os.environ.get('NBOX', '20000'))
tot = arb(0)
for label, f, qstop, gsign, utarget in [('high', fA, 0.11, +1, uB), ('low', fB, 0.09, -1, uA)]:
    if os.environ.get('CERT_PLANT') == 'gsign' and label == 'low':
        gsign = -gsign       # planted control: a false claim about the direction of the slow flow on one arc
    best = None
    for nbox in (NBOX,):
        I, used = arc(arb(f['q']), arb(f['E']), qstop, nbox, label, gsign, utarget)
    # the arc integral overshoots by the last box (u beyond the other fold value): enclosure of the true T0 piece
    OUT['arcs'][label] = dict(boxes_used=used, integral_du_over_g_mid=I.mid().str(12), radius=float(I.rad()))
    print(label, 'arc boxes', used, 'int du/g', I.mid().str(8), '+/-', float(I.rad())); WID.clear()
    tot += abs(I)
OUT['T0'] = dict(mid=tot.mid().str(12), radius=float(tot.rad()), lower=float(tot.lower()), upper=float(tot.upper()))
print('T0 in [%.4f, %.4f]' % (float(tot.lower()), float(tot.upper())))
OUT['runtime_s'] = round(time.time() - T0clock, 1)
json.dump(OUT, open(os.environ.get('CERT_OUT', os.path.join(HERE, 'cert_manifold.json')), 'w'), indent=1)
print('CERTIFIED', OUT['runtime_s'], 's')
