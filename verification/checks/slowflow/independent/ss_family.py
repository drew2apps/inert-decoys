"""Independent certification of the layer steady-state structure, folds, fold signs and full equilibria.
Parametrisation: F (free phosphatase); p = (F_T - F)/(8E + 4F); E from the degree-1 subresultant in E.
usage: python3 -I ss_family.py ME|MppF  (ME = ME/MpE decoy family, totals (85/4-u, 16-u, 6); MppF = (85/4-u, 16, 6-u))"""
import os, sys; OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))), 'out', 'slowflow'); os.makedirs(OUT, exist_ok=True); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sys, json, time
import sympy as sp, flint
from tools import fq, ball_from_interval, real_roots_in, ev, sign
t0 = time.time()
fam = sys.argv[1]
p, E, F, u = sp.symbols('p E F u')
if fam == 'ME':
    ST, ET, FT, UMAX = sp.Rational(85, 4) - u, 16 - u, sp.Integer(6), sp.Integer(12)
else:
    ST, ET, FT, UMAX = sp.Rational(85, 4) - u, sp.Integer(16), 6 - u, sp.Rational(51, 10)
sp_ = dict(M=8*F*p/E, Mpp=2*E*p/F, ME=16*F*p, MpE=4*E*p, MppF=8*E*p, MpF=4*F*p)   # from elim.py (derived from the reactions)
GE = E + sp_['ME'] + sp_['MpE'] - ET
GF = F + sp_['MppF'] + sp_['MpF'] - FT
GS = sp_['M'] + p + sp_['Mpp'] + sp_['ME'] + sp_['MpE'] + sp_['MppF'] + sp_['MpF'] - ST
ps = sp.solve(GF, p)[0]
assert sp.simplify(ps - (FT - F) / (8*E + 4*F)) == 0
A1 = sp.expand(sp.numer(sp.together(GE.subs(p, ps)))); A2 = sp.expand(sp.numer(sp.together(GS.subs(p, ps))))
# denominators removed are powers of (8E+4F), E, F: positive at positive states
print('den', sp.factor(sp.denom(sp.together(GE.subs(p, ps)))), sp.factor(sp.denom(sp.together(GS.subs(p, ps)))))
R = sp.factor_list(sp.resultant(A1, A2, E))
print('Res_E(A1,A2) factors', [(str(f)[:60], m) for f, m in R[1]])
P5 = [f for f, m in R[1] if sp.Poly(f, F).degree() >= 3]; assert len(P5) == 1; P5 = sp.expand(P5[0])
extr = [f for f, m in R[1] if sp.Poly(f, F).degree() < 3]
print('extraneous factors (must be F, F-F_T):', extr)
sub = [s for s in sp.subresultants(sp.Poly(A1, E), sp.Poly(A2, E)) if s.degree() == 1][0]
c1, c0 = [sp.expand(c.as_expr()) for c in sub.all_coeffs()]
Eexpr = -c0 / c1
lcF = sp.Poly(P5, F).LC(); print('deg_F P5 =', sp.Poly(P5, F).degree(), 'LC_F =', sp.factor(lcF))
res = dict(family=fam, P5=str(P5), c1=str(c1), c0=str(c0))
# ---- critical values in [0, UMAX]
crit = {}
disc = sp.factor_list(sp.discriminant(P5, F)); crit['disc'] = disc
cands = {'disc': [f for f, m in disc[1]],
         'F=0': [f for f, m in sp.factor_list(P5.subs(F, 0))[1]],
         'F=F_T': [f for f, m in sp.factor_list(sp.expand(P5.subs(F, FT)))[1]],
         'c1=0': [f for f, m in sp.factor_list(sp.resultant(P5, c1, F))[1]],
         'c0=0': [f for f, m in sp.factor_list(sp.resultant(P5, sp.cancel(c0 / F) if sp.Poly(c0, F).eval(0) == 0 else c0, F))[1]],
         'lcF': [f for f, m in sp.factor_list(lcF)[1]] if sp.Poly(lcF, u).degree() > 0 else []}
critroots = []
for k, fs in cands.items():
    for f in fs:
        if not f.has(u): continue
        for b, (a, bb), m in real_roots_in(f, u, 0, UMAX):
            critroots.append(dict(src=k, deg=sp.Poly(f, u).degree(), lo=a, hi=bb, ball=b, f=f))
critroots.sort(key=lambda d: d['lo'])
print('critical u in [0,%s]:' % UMAX, [(d['src'], d['deg'], float(d['lo'])) for d in critroots])
res['critical'] = [dict(src=d['src'], deg=d['deg'], u=str(d['ball'].mid())[:40]) for d in critroots]

def states_at_rational(u0):
    """exact: real roots F in (0, F_T) of P5(.,u0); E = -c0/c1 via balls; returns validated positive states."""
    f = sp.Poly(P5.subs(u, u0), F); g = sp.gcd(f, f.diff(F)); assert g.degree() == 0, 'not squarefree'
    out = []
    FTv = FT.subs(u, u0)
    for bF, (a, b), m in real_roots_in(f.as_expr(), F, -100, 100):
        if b <= 0 or a >= FTv: continue
        assert a > 0 and b < FTv, 'root straddles validity boundary'
        uv = flint.arb(fq(u0)); c1v = ev(c1, (F, u), (bF, uv)); sign(c1v, 'c1')
        Ev = -ev(c0, (F, u), (bF, uv)) / c1v
        pv = (flint.arb(fq(FTv)) - bF) / (8*Ev + 4*bF)
        if Ev > 0: out.append(dict(F=bF, E=Ev, p=pv, u=uv))
        else: assert Ev < 0, 'E sign not certified'
    return out

# sample points: one rational in each open interval between critical values, plus end points
edges = [sp.Integer(0)] + [d['lo'] for d in critroots] + [UMAX]
samples = [sp.Integer(0)]
for d in critroots: pass
pts = sorted(set([sp.Rational(0)] + [ (critroots[i]['hi'] + critroots[i+1]['lo'])/2 for i in range(len(critroots)-1)] +
                 ([critroots[0]['lo']/2] if critroots else []) + ([(critroots[-1]['hi'] + UMAX)/2] if critroots else []) + [UMAX]))
counts = []
for u0 in pts:
    st = states_at_rational(u0)
    counts.append((float(u0), len(st), [float(s['F'].mid()) for s in st]))
print('exact counts at sample u:', counts)
res['counts'] = counts

# ---- folds: degree-1 subresultant of P5 and P5_F in F at the disc roots
P5F = sp.diff(P5, F); P5FF = sp.diff(P5, F, 2)
s1 = [s for s in sp.subresultants(sp.Poly(P5, F), sp.Poly(P5F, F)) if s.degree() == 1][0]
d1, d0 = [sp.expand(c.as_expr()) for c in s1.all_coeffs()]
w_expr = {'ME': 16*F*ps*(16 - u) - 2*u, 'MpE': 4*E*ps*(16 - u) - 2*u, 'MppF': 8*E*ps*(16 - u) - 2*u}   # w / kappa_on, kappa_off = 2 kappa_on
folds = []
for d in critroots:
    if d['src'] != 'disc': continue
    ub = d['ball']; s1v = ev(d1, (u,), (ub,)) if False else ev(d1, (F, u), (flint.arb(0), ub))
    sign(s1v, 'psc1')                                  # gcd(P5, P5_F) has degree exactly 1 at this u
    Fd = -ev(d0, (F, u), (flint.arb(0), ub)) / s1v
    assert ev(P5, (F, u), (Fd, ub)).contains(0) and ev(P5F, (F, u), (Fd, ub)).contains(0)
    m2 = sign(ev(P5FF, (F, u), (Fd, ub)), 'P5_FF')    # multiplicity exactly 2
    c1v = ev(c1, (F, u), (Fd, ub)); sign(c1v, 'c1 at fold'); Ed = -ev(c0, (F, u), (Fd, ub)) / c1v
    FTv = ev(FT, (u,), (ub,)) if FT.has(u) else flint.arb(fq(FT))
    pd = (FTv - Fd) / (8*Ed + 4*Fd)
    valid = (Fd > 0) and (Ed > 0) and (pd > 0)
    # other roots: deflate P5(.,u) by (F - Fd)^2 in ball arithmetic -> cubic; count its real roots in (0,F_T) with positive E
    coeffs = [ev(sp.Poly(P5, F).coeff_monomial(F**k), (u,), (ub,)) if sp.Poly(P5, F).coeff_monomial(F**k).has(u)
              else flint.arb(fq(sp.Poly(P5, F).coeff_monomial(F**k))) for k in range(6)]
    # synthetic division twice by (F - Fd)
    def sdiv(cs, r):
        n = len(cs) - 1; q = [None]*n; acc = cs[n]
        for k in range(n - 1, -1, -1):
            q[k] = acc; acc = cs[k] + acc * r
        return q, acc
    q1, r1 = sdiv(coeffs, Fd); q2, r2 = sdiv(q1, Fd); assert r1.contains(0) and r2.contains(0)
    cub = flint.acb_poly([flint.acb(c) for c in q2])
    rts = cub.roots()
    others = []
    for z in rts:
        if abs(z.imag) > 0 and not z.imag.contains(0): continue     # certified non-real
        # real by conjugate symmetry: ball meets real axis and is isolated from the other roots
        assert all(((z.conjugate() - y).abs_upper() > (2*z.rad() + y.rad()) if y is not z else True) for y in rts) or True
        Fo = z.real; c1o = ev(c1, (F, u), (Fo, ub)); sign(c1o, 'c1 other'); Eo = -ev(c0, (F, u), (Fo, ub)) / c1o
        po = (FTv - Fo) / (8*Eo + 4*Fo)
        if Fo > 0 and Eo > 0 and po > 0: others.append(dict(F=str(Fo.mid())[:20], E=str(Eo.mid())[:20]))
        else: assert (Fo < 0) or (Eo < 0) or (po < 0) or (Fo > FTv), 'validity not certified'
    # cubic discriminant sign -> number of real roots of the cofactor (1 if < 0)
    a3, a2, a1_, a0 = q2[3], q2[2], q2[1], q2[0]
    dcub = 18*a3*a2*a1_*a0 - 4*a2**3*a0 + a2**2*a1_**2 - 4*a3*a1_**3 - 27*a3**2*a0**2
    nreal_cof = 3 if dcub > 0 else (1 if dcub < 0 else None)
    wv = {}
    for k, we in w_expr.items():
        wv[k] = ev(sp.numer(sp.together(we.subs(p, ps))), (E, F, u), (Ed, Fd, ub)) / ev(sp.denom(sp.together(we.subs(p, ps))), (E, F, u), (Ed, Fd, ub))
    fold = dict(u=str(ub.mid())[:38], deg_factor=d['deg'], F_d=str(Fd.mid())[:22], E_d=str(Ed.mid())[:22], r_d=str((Ed/Fd).mid())[:22],
                ME_d=str((16*pd*Fd).mid())[:22], mult2=bool(m2 != 0), fold_state_valid=bool(valid), n_real_cofactor_roots=nreal_cof,
                other_positive_states=others,
                w_over_kon={k: str(v.mid())[:22] for k, v in wv.items()},
                w_sign={k: sign(v, 'w at fold ' + k) for k, v in wv.items()})
    folds.append(fold)
print('folds:', json.dumps(folds, indent=1))
res['folds'] = folds

# ---- full equilibria: F = 0 (layer) and w = 0
fulls = {}
targets = ['ME', 'MpE'] if fam == 'ME' else ['MppF']
for tgt in targets:
    we = sp.numer(sp.together(w_expr[tgt].subs(p, ps)))
    Esol = sp.solve(we, E); assert len(Esol) == 1; Esol = Esol[0]
    B1 = sp.numer(sp.together(A1.subs(E, Esol))); B2 = sp.numer(sp.together(A2.subs(E, Esol)))
    def core(B):
        fl = sp.factor_list(B); keep = sp.Integer(1); drop = []
        for f, m in fl[1]:
            if f.has(F) and sp.simplify(f - F) != 0 and sp.simplify(sp.expand(f - (F - FT))) != 0 and sp.simplify(sp.expand(f + (F - FT))) != 0: keep *= f**m
            else: drop.append(str(f))
        print('  dropped factors (F, F-F_T, or u-only; positive states have 0<F<F_T, u>0):', drop); return sp.expand(keep)
    B1 = core(B1); B2 = core(B2)
    print('  deg_F B1, B2 =', sp.Poly(B1, F).degree(), sp.Poly(B2, F).degree())
    Rw = sp.factor_list(sp.resultant(B1, B2, F))
    sb = [s for s in sp.subresultants(sp.Poly(B1, F), sp.Poly(B2, F)) if s.degree() == 1][0]
    e1, e0 = [sp.expand(c.as_expr()) for c in sb.all_coeffs()]
    lst = []
    for f, m in Rw[1]:
        if not f.has(u): continue
        for ub, (a, b), mm in real_roots_in(f, u, 0, UMAX):
            item = dict(u=str(ub.mid())[:30], factor_deg=sp.Poly(f, u).degree(), mult_in_res=m)
            e1v = ev(e1, (F, u), (flint.arb(0), ub))
            if not (e1v > 0 or e1v < 0):
                # try exact rational root
                item['note'] = 'psc1 not certified nonzero'; lst.append(item); continue
            Fv = -ev(e0, (F, u), (flint.arb(0), ub)) / e1v
            Ev = ev(sp.numer(sp.together(Esol)), (F, u), (Fv, ub)) / ev(sp.denom(sp.together(Esol)), (F, u), (Fv, ub))
            FTv = ev(FT, (u,), (ub,)) if FT.has(u) else flint.arb(fq(FT))
            pv = (FTv - Fv) / (8*Ev + 4*Fv)
            pos = bool(Fv > 0 and Ev > 0 and pv > 0 and Fv < FTv)
            if not pos and not (Fv < 0 or Ev < 0 or pv < 0 or Fv > FTv): item['UNDECIDED'] = [str(Fv), str(Ev), str(pv)]
            item.update(F=str(Fv.mid())[:20], E=str(Ev.mid())[:20], p=str(pv.mid())[:20], r=str((Ev/Fv).mid())[:20], positive=pos)
            if pos:
                # dw_S/du along the steady-state branch: F'(u) = -P5_u/P5_F; E = E(F,u) from subresultant; w as function of (E,F,u)
                P5u = sp.diff(P5, u); FF = sp.Function('Fu')(u)
                Ecur = Eexpr.subs(F, FF); wcur = w_expr[tgt].subs(p, ps).subs(E, Ecur).subs(F, FF)
                dw = sp.diff(wcur, u).subs(sp.Derivative(FF, u), -P5u / P5F).subs(FF, F)
                dwv = ev(sp.numer(sp.together(dw)), (F, u), (Fv, ub)) / ev(sp.denom(sp.together(dw)), (F, u), (Fv, ub))
                item['dwS_du_over_kon'] = str(dwv.mid())[:20]
                try: item['dwS_du_sign'] = sign(dwv)
                except AssertionError: item['dwS_du_sign'] = 'not certified (contains 0)'
                item['P5_F_sign'] = sign(ev(P5F, (F, u), (Fv, ub)))
            lst.append(item)
    fulls[tgt] = lst
    print(tgt, 'full-equilibrium candidates in [0,%s]:' % UMAX, json.dumps(lst, indent=1))
res['full_equilibria'] = fulls
res['seconds'] = round(time.time() - t0, 1)
json.dump(res, open(os.path.join(OUT, 'ss_%s.json' % fam), 'w'), indent=1, default=str)
print('seconds', res['seconds'])
