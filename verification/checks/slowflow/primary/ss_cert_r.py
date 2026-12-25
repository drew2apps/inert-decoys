"""Certified structure of the layer steady states on u in [0,12] (r = E/F parametrisation, regular for u != u_s),
fold data, full equilibria (w = 0) for decoys on ME and MpE.  Rigorous: exact sympy algebra + flint/arb balls."""
import os, sys; OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))), 'out', 'slowflow'); os.makedirs(OUT, exist_ok=True); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp, json, time, flint, numpy as np
from alg_tools import *
t0 = time.time()
A = json.load(open(os.path.join(OUT, 'ss_alg_r.json')))
rs_ = sp.symbols('r')
SW = lambda e: sp.expand(sp.sympify(e).subs(rs_, p)) if not isinstance(e, sp.Basic) else sp.expand(e.subs(rs_, p))
Q = SW(A['Q']); Qr = sp.diff(Q, p); Qrr = sp.diff(Q, p, 2); Qu = sp.diff(Q, u)
PN, PD, FN, FD = [SW(A[k]) for k in ('pn', 'pd', 'fn', 'fd')]
nJ, dJ = SW(A['nJ']), SW(A['dJ'])
nW = {d: SW(A['nW_'+d]) for d in ('ME', 'MpE')}; dW = {d: SW(A['dW_'+d]) for d in ('ME', 'MpE')}
LO, HI = 0, 12
def is_valid(vals):
    """certified True/False for: r>0, p_r>0, F_r>0 at arb values; raises if undecidable"""
    r_ = vals['p']; pr = ev(PN, vals)/ev(PD, vals); Fr = ev(FN, vals)/ev(FD, vals)
    if r_ > 0 and pr > 0 and Fr > 0: return True
    if r_ < 0 or pr < 0 or Fr < 0: return False
    raise ValueError('validity undecided')
def state(vals):
    r_ = vals['p']; pr = ev(PN, vals)/ev(PD, vals); Fr = ev(FN, vals)/ev(FD, vals)
    return {'r': r_, 'p': pr, 'F': Fr, 'E': r_*Fr, 'ME': 16*pr*Fr}
log = {'parametrisation': 'r = E/F; p = pn/pd, F = fn/fd', 'Q': str(Q).replace('p', 'r')}
# ---- A. critical values ----
crit = []
for k in ['disc', 'R_r0', 'R_pn', 'R_pd', 'R_fn', 'R_fd', 'R_nJ', 'R_dJ']:
    for f, m in A[k]['factors']:
        for x, mm in real_roots_int(sp.sympify(f), u, LO, HI):
            crit.append([round(float(x.mid()), 10), k, f[:30]])
log['critical'] = crit
print('critical', crit, flush=True)
assert sp.Poly(Q, p).LC() == 6
f11 = [sp.sympify(f) for f, m in A['disc']['factors'] if sp.degree(sp.sympify(f), u) == 11][0]
q2 = u**2 - 32*u + 184
assert sp.Poly(f11, u).is_irreducible and sp.gcd(f11, sp.diff(f11, u)) == 1
U1, U2 = [x for x, m in real_roots_int(f11, u, LO, HI)]
US = real_roots_int(q2, u, LO, HI)[0][0]
assert set(round(c[0], 6) for c in crit) == {round(float(U1.mid()), 6), round(float(US.mid()), 6), round(float(U2.mid()), 6)}
log['u1'] = str(U1); log['u2'] = str(U2); log['u_s'] = '16-6*sqrt(2) = ' + str(US)
# ---- B. exact counts at rational sample points (one per open interval suffices; more for evidence) ----
def valid_states_rational(u0):
    out = []
    for x, m in real_roots_int(sp.expand(Q.subs(u, u0)), p, -10**6, 10**6):
        vals = {'p': x, 'u': to_arb(u0)}
        if (x < 0): continue
        if is_valid(vals):
            st = state(vals); st['mult'] = m; st['detJ'] = sgn(ev(nJ, vals)/ev(dJ, vals)); out.append(st)
    return out
samples = ['0', '3', '6', '27/4', '69/10', '7', '15/2', '61/8', '8', '17/2', '43/5', '87/10', '9', '10', '11', '12']
log['samples'] = {}
for s in samples:
    st = valid_states_rational(sp.Rational(s))
    log['samples'][s] = [{'r': float(x['r'].mid()), 'ME': float(x['ME'].mid()), 'mult': x['mult'], 'detJ_sign': x['detJ']} for x in st]
    print('u =', s, log['samples'][s], flush=True)
# ---- C. folds ----
def cert_root_intervals(uball, approx, h):
    out = []
    for a in approx:
        lo = to_arb(sp.nsimplify(a - h, rational=True)); hi = to_arb(sp.nsimplify(a + h, rational=True))
        s1 = sgn(ev(Q, {'p': lo, 'u': uball})); s2 = sgn(ev(Q, {'p': hi, 'u': uball}))
        assert s1 != s2, 'no certified sign change'
        box = lo.union(hi); vals = {'p': box, 'u': uball}
        mono = sgn(ev(Qr, vals))          # Q monotone on the box => exactly one root there, simple
        assert is_valid(vals)
        out.append({'lo': lo, 'hi': hi, 'box': box, 'interval': [float(lo.mid()), float(hi.mid())]})
    return out
def approx_valid(uf, exclude=None):
    cs = [float(c) for c in sp.Poly(Q.subs(u, uf), p).all_coeffs()]
    good = []
    for z in np.roots(cs):
        if abs(z.imag) > 1e-7 or z.real <= 0: continue
        r_ = z.real
        pr = float(PN.subs({p: r_, u: uf}))/float(PD.subs({p: r_, u: uf})); Fr = float(FN.subs({p: r_, u: uf}))/float(FD.subs({p: r_, u: uf}))
        if pr > 0 and Fr > 0 and (exclude is None or abs(r_-exclude) > 1e-3): good.append(r_)
    return sorted(good)
comb, cs_, ct_ = deg1_combination(Q, Qr)
Afold = sp.Poly(comb, p).all_coeffs()
log['fold_combination_identity_checked'] = True
log['folds'] = {}
for name, UF in [('u1', U1), ('u2', U2)]:
    a_, b_ = [ev(c, {'p': flint.arb(0), 'u': UF}) for c in Afold]
    assert not a_.contains(0)
    rd = -b_/a_; vals = {'p': rd, 'u': UF}
    assert ev(Q, vals).contains(0) and ev(Qr, vals).contains(0)
    st = state(vals)
    info = {'u': str(UF), 'r_double': str(rd), 'Qrr_sign(=> multiplicity exactly 2)': sgn(ev(Qrr, vals)),
            'double_root_valid': is_valid(vals), 'Qu_sign_at_double_root': sgn(ev(Qu, vals)),
            'detJ_contains_0_at_fold': (ev(nJ, vals)/ev(dJ, vals)).contains(0), 'ME_at_fold': str(st['ME']),
            'w_ME_sign': sgn(ev(nW['ME'], vals)/ev(dW['ME'], vals)), 'w_ME': str(ev(nW['ME'], vals)/ev(dW['ME'], vals)),
            'w_MpE_sign': sgn(ev(nW['MpE'], vals)/ev(dW['MpE'], vals)), 'w_MpE': str(ev(nW['MpE'], vals)/ev(dW['MpE'], vals))}
    others = approx_valid(float(UF.mid()), exclude=float(rd.mid()))
    ci = cert_root_intervals(UF, others, 1e-7)
    assert len(ci) == 1
    info['simple_root_interval'] = ci[0]['interval']
    info['simple_root_detJ_sign'] = sgn(ev(nJ, {'p': ci[0]['box'], 'u': UF})/ev(dJ, {'p': ci[0]['box'], 'u': UF}))
    info['simple_root_ME'] = str(state({'p': ci[0]['box'], 'u': UF})['ME'])
    if rd < ci[0]['lo']: info['order'] = 'r_double < r_simple'
    elif rd > ci[0]['hi']: info['order'] = 'r_double > r_simple'
    else: raise ValueError('order undecided')
    log['folds'][name] = info
    print(name, info, flush=True)
# ---- D. full equilibria ----
log['full_equilibria'] = {}
for dec in ['ME', 'MpE']:
    comb, _, _ = deg1_combination(Q, nW[dec]); Ac = sp.Poly(comb, p).all_coeffs()
    eqs = []
    for f, m in A['R_nW_'+dec]['factors']:
        f = sp.sympify(f)
        for UE, mm in real_roots_int(f, u, LO, HI):
            ent = {'u': str(UE), 'factor_degree': sp.degree(f, u), 'factor_multiplicity': m}
            if sp.expand(f - q2) == 0:
                ent['note'] = 'u = u_s: see ss_us.py'; eqs.append(ent); continue
            a_, b_ = [ev(c, {'p': flint.arb(0), 'u': UE}) for c in Ac]
            if a_.contains(0):
                ent['note'] = 'combination degenerate'; eqs.append(ent); print(dec, ent); continue
            rq = -b_/a_; vals = {'p': rq, 'u': UE}
            ent['r'] = str(rq); ent['valid'] = is_valid(vals)
            if ent['valid']:
                others = approx_valid(float(UE.mid()))
                ci = cert_root_intervals(UE, others, 1e-7)
                idx = [i for i, c in enumerate(ci) if rq > c['lo'] and rq < c['hi']]
                assert len(idx) == 1
                ent['n_layer_states'] = len(ci); ent['index_in_r_order'] = idx[0]
                Qr_ = ev(Qr, vals); Qu_ = ev(Qu, vals); Wr = ev(sp.diff(nW[dec], p), vals); Wu = ev(sp.diff(nW[dec], u), vals)
                ent['Qr_sign'] = sgn(Qr_)
                try: ent['dw_du_along_branch_sign'] = sgn((Wu - Wr*Qu_/Qr_)/ev(dW[dec], vals))
                except ValueError: ent['dw_du_along_branch_sign'] = 'undetermined (ball contains 0): ' + str((Wu - Wr*Qu_/Qr_)/ev(dW[dec], vals))
                ent['detJ_sign'] = sgn(ev(nJ, vals)/ev(dJ, vals))
                st = state(vals); ent['ME'] = str(st['ME']); ent['p'] = str(st['p'])
            eqs.append(ent); print(dec, ent, flush=True)
    log['full_equilibria'][dec] = eqs
log['time_s'] = time.time() - t0
json.dump(log, open(os.path.join(OUT, 'ss_cert_r.json'), 'w'), indent=1, default=str)
print('done', time.time() - t0)
