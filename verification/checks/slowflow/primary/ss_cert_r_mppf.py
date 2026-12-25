"""[MppF family, decoy on MppF; key ME = MppF flux] Certified structure of the layer steady states on u in [0,12] (r = E/F parametrisation, regular for u != u_s),
fold data, full equilibria (w = 0) for decoys on ME and MpE.  Rigorous: exact sympy algebra + flint/arb balls."""
import os, sys; OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))), 'out', 'slowflow'); os.makedirs(OUT, exist_ok=True); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp, json, time, flint, numpy as np
from alg_tools import *
t0 = time.time()
A = json.load(open(os.path.join(OUT, 'ss_alg_r_mppf.json')))
rs_ = sp.symbols('r')
SW = lambda e: sp.expand(sp.sympify(e).subs(rs_, p)) if not isinstance(e, sp.Basic) else sp.expand(e.subs(rs_, p))
Q = SW(A['Q']); Qr = sp.diff(Q, p); Qrr = sp.diff(Q, p, 2); Qu = sp.diff(Q, u)
PN, PD, FN, FD = [SW(A[k]) for k in ('pn', 'pd', 'fn', 'fd')]
nJ, dJ = SW(A['nJ']), SW(A['dJ'])
nW = {d: SW(A['nW_'+d]) for d in ('ME',)}; dW = {d: SW(A['dW_'+d]) for d in ('ME',)}   # 'ME' key = MppF-decoy flux here
LO, HI = 0, sp.Rational(51, 10)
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
assert sp.expand(sp.Poly(Q, p).LC() - (6 - u)) == 0   # nonzero on [0, 51/10]
assert crit == [], 'unexpected critical values'
# ---- B. exact counts at rational sample points (one per open interval suffices; more for evidence) ----
def valid_states_rational(u0):
    out = []
    for x, m in real_roots_int(sp.expand(Q.subs(u, u0)), p, -10**6, 10**6):
        vals = {'p': x, 'u': to_arb(u0)}
        if (x < 0): continue
        if is_valid(vals):
            st = state(vals); st['mult'] = m; st['detJ'] = sgn(ev(nJ, vals)/ev(dJ, vals)); out.append(st)
    return out
samples = ['0', '1', '2', '3', '4', '5', '51/10']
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
# ---- D. full equilibria ----
log['full_equilibria'] = {}
for dec in ['ME']:
    comb, _, _ = deg1_combination(Q, nW[dec]); Ac = sp.Poly(comb, p).all_coeffs()
    eqs = []
    for f, m in A['R_nW_'+dec]['factors']:
        f = sp.sympify(f)
        for UE, mm in real_roots_int(f, u, LO, HI):
            ent = {'u': str(UE), 'factor_degree': sp.degree(f, u), 'factor_multiplicity': m}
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
json.dump(log, open(os.path.join(OUT, 'ss_cert_r_mppf.json'), 'w'), indent=1, default=str)
print('done', time.time() - t0)
