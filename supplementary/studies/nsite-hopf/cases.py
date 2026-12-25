"""Exact Hopf certificates for n-site cycles (n = 3, 4; irreversible, reversible, mixed binding).

Base point: rationalised convex parameters near the certified three-site point of check `inert-binder-certified-hopf`.
Each case: concentrations x and fluxes (per-site catalytic flux f_i, unbinding fluxes u_c); the family varies
h_M0 = 1/x_M0 with all fluxes fixed (rate constants k_r = v_r / x^{y_r} stay positive). Output: exact crossing
certificate (hopfcert.certify) and a ball enclosure of the first Lyapunov coefficient at the crossing (l1ball).
Usage: python3 cases.py [--write]
"""
import sys, os, json, time
from fractions import Fraction as Fr
import sympy as sp
from flint import arb
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
import nlib as L, hopfcert as HC, l1ball as LB

BASE_X = {'M0': '25.4887', 'M1': '1.26788', 'M2': '253.323', 'M3': '383.564', 'E': '0.0189875', 'F': '0.387725',
          'M0E': '0.00107641', 'M1E': '0.0861431', 'M2E': '86.9688', 'M1F': '2.54629', 'M2F': '0.00158192',
          'M3F': '0.0212472'}
BASE_F = ['0.0119028', '0.00155855', '0.0813027']
# new site (n = 4): small concentrations and a small flux (the regime of the site-addition theorem)
NEW4 = {'M3E': '1e-6', 'M4': '1e-6', 'M4F': '1e-6'}
F4 = '1e-6'

def setup(n, rev, unb):
    """rev: set of complexes with unbinding; unb: unbinding flux for each (same value)."""
    net = L.nsite(n, rev)
    if rev == 'all': rev = set([f'M{i}E' for i in range(n)] + [f'M{i}F' for i in range(1, n + 1)])
    X = dict(BASE_X); X.update(NEW4 if n == 4 else {})
    f = BASE_F + ([F4] if n == 4 else [])
    x = [Fr(X[s]) for s in net['sp']]
    v = []
    for a, b, lab, i, kind in net['rx']:
        site = i - 1 if lab[1] == 'F' else i  # dephosphorylation of M_i reverses site i-1
        comp = f'M{i}E' if lab[1] == 'E' else f'M{i}F'
        u = Fr(unb) if comp in rev else Fr(0)
        if kind == 'cat': v.append(Fr(f[site]))
        elif kind == 'bind': v.append(Fr(f[site]) + u)
        else: v.append(u)
    k = L.rates(net, x, v)
    assert all(z == 0 for z in L.rhs(net, x, k)) and all(kk > 0 for kk in k)
    return net, x, v

def run(name, n, rev, unb):
    t0 = time.time()
    net, x, v = setup(n, rev, unb)
    j = net['idx']['M0']
    a, Hs = HC.polys(net, x, v, j, 3)
    Hm = Hs[-1]
    roots = [r for r in sp.Poly(Hm).real_roots() if r > 0]
    h0 = 1 / x[j]
    r = min(roots, key=lambda r: abs(float(r) - float(h0)))
    (lo, hi), _ = [I for I in Hm.intervals(eps=sp.Rational(1, 10**90)) if I[0][0] <= r <= I[0][1]][0]
    blo = sp.Rational(sp.floor(r * 10**12), 10**12); bhi = blo + sp.Rational(1, 10**12)
    res, _, _ = HC.certify(net, x, v, j, 3, blo, bhi)
    # ball containing the whole isolating interval [lo, hi] (hence t*): union of the exact endpoint balls
    tball = (arb(lo.p) / lo.q).union(arb(hi.p) / hi.q)
    assert tball.contains(arb(lo.p) / lo.q) and tball.contains(arb(hi.p) / hi.q)
    l1, lam, _ = LB.l1_ball(net, x, v, j, tball, 3.5e-4)
    out = dict(case=name, n=n, binding=sorted(rev) if rev != 'all' else 'all', unbinding_flux=str(unb),
               s=res['s'], parameter='h_M0 = 1/x_M0 (fluxes fixed)', bracket=[str(blo), str(bhi)],
               t_star=str(sp.N(r, 40)), H_sminus1_degree=res['Hm_degree'],
               as_pos=bool(res['as_pos']), H_low_pos=bool(res['H_low_pos']), sign_change=bool(res['sign_change']),
               transversal=bool(res['transversal']), certified_crossing=bool(res['ok']),
               t_star_isolating_interval=[str(lo), str(hi)], omega=str(lam.imag), l1=str(l1), l1_negative=bool(l1 < 0),
               l1_normalisation='Kuznetsov (3.20) in the chart with E, F, M0 eliminated; q_M1 = 1, <p,q> = 1; only the sign is intrinsic',
               concentrations={s: str(xx) for s, xx in zip(net['sp'], x)},
               fluxes={rr[2]: str(vv) for rr, vv in zip(net['rx'], v)}, seconds=round(time.time() - t0, 1))
    return out

CASES = [('3site_irreversible', 3, set(), 0),
         ('3site_reversible_small', 3, 'all', Fr(1, 10**6)),
         ('3site_reversible_O1', 3, 'all', Fr(1, 100)),
         ('3site_mixed_E_only', 3, {'M0E', 'M1E', 'M2E'}, Fr(1, 10**4)),
         ('4site_irreversible', 4, set(), 0),
         ('4site_reversible', 4, 'all', Fr(1, 10**6))]

if __name__ == '__main__':
    only = [a for a in sys.argv[1:] if not a.startswith('--')]
    results = []
    for name, n, rev, unb in CASES:
        if only and name not in only: continue
        try:
            o = run(name, n, rev, unb)
        except Exception as e:
            o = dict(case=name, error=repr(e))
        results.append(o)
        print(json.dumps({k: o[k] for k in o if k not in ('concentrations', 'fluxes')}))
        sys.stdout.flush()
    if '--write' in sys.argv:
        for o in results:
            json.dump(o, open(os.path.join(H, f"cert_{o['case']}.json"), 'w'), indent=1)
