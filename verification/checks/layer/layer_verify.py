"""Exact verifier for the layer Lyapunov certificates (written from the definitions in the paper).
Model: plain DFC, 9 species, 12 mass-action reactions; stoichiometry built here; conservation laws checked as left kernel vectors.
Checks, all in exact rationals (python-flint fmpq_mpoly / fmpq):
  (A) the polynomial identity  -grad_x V . f - eta |fb|^2 - RHS == 0  coefficient by coefficient;
  (B) every Gram matrix symmetric and positive definite (own LDL^T over fmpq);
  (C) eta > 0, all scale constants > 0, rates equal to expected, totals equal to expected;
  (D) every multiplier is >= 0 on K(tau) for tau in [0,1]: g_i are exactly (species conc.)/(positive const), B_j, (1-tau), tau.
usage: python3 -I rv_verify.py <cert.json> [--expect Sa,Ea,Fa,Sb,Eb,Fb] [--rates paper|file]
Prints one JSON line of results."""
import sys, json, time
from fractions import Fraction as Fr
import flint

PAPER = dict(a1=Fr(2), b1=Fr(0), k1=Fr(1), a2=Fr(1), b2=Fr(0), k2=Fr(1, 4), a3=Fr(1, 2), b3=Fr(0), l2=Fr(1, 8), a4=Fr(16), b4=Fr(0), l1=Fr(4))
SPECIES = ['M', 'Mp', 'Mpp', 'E', 'F', 'ME', 'MpE', 'MppF', 'MpF']
# (reactants, products, rate-constant name): M+E<->ME->Mp+E ; Mp+E<->MpE->Mpp+E ; Mpp+F<->MppF->Mp+F ; Mp+F<->MpF->M+F
REACTIONS = [({'M': 1, 'E': 1}, {'ME': 1}, 'a1'), ({'ME': 1}, {'M': 1, 'E': 1}, 'b1'), ({'ME': 1}, {'Mp': 1, 'E': 1}, 'k1'),
             ({'Mp': 1, 'E': 1}, {'MpE': 1}, 'a2'), ({'MpE': 1}, {'Mp': 1, 'E': 1}, 'b2'), ({'MpE': 1}, {'Mpp': 1, 'E': 1}, 'k2'),
             ({'Mpp': 1, 'F': 1}, {'MppF': 1}, 'a3'), ({'MppF': 1}, {'Mpp': 1, 'F': 1}, 'b3'), ({'MppF': 1}, {'Mp': 1, 'F': 1}, 'l2'),
             ({'Mp': 1, 'F': 1}, {'MpF': 1}, 'a4'), ({'MpF': 1}, {'Mp': 1, 'F': 1}, 'b4'), ({'MpF': 1}, {'M': 1, 'F': 1}, 'l1')]
CONS = {'S': {'M': 1, 'Mp': 1, 'Mpp': 1, 'ME': 1, 'MpE': 1, 'MppF': 1, 'MpF': 1}, 'E': {'E': 1, 'ME': 1, 'MpE': 1}, 'F': {'F': 1, 'MppF': 1, 'MpF': 1}}

def q(x):
    x = Fr(x); return flint.fmpq(x.numerator, x.denominator)

def check_conservation():
    for rea, pro, _ in REACTIONS:
        for law in CONS.values():
            d = sum(law.get(s, 0) * (pro.get(s, 0) - rea.get(s, 0)) for s in SPECIES)
            assert d == 0
    return True

def species_rates(conc, rates):
    dot = {s: 0 * conc['M'] for s in SPECIES}
    for rea, pro, nm in REACTIONS:
        r = conc['M'] * 0 + q(rates[nm])
        for s, m in rea.items():
            for _ in range(m): r = r * conc[s]
        for s in SPECIES:
            nu = pro.get(s, 0) - rea.get(s, 0)
            if nu: dot[s] = dot[s] + r * nu
    return dot

def ldl_pd(G):
    n = len(G); A = [row[:] for row in G]
    for k in range(n):
        if not A[k][k] > 0: return False, k
        piv = A[k][k]
        for i in range(k + 1, n):
            if A[i][k] != 0:
                fct = A[i][k] / piv
                for j in range(k + 1, n): A[i][j] -= fct * A[k][j]
    return True, n

def quad(G, basis):
    out = None
    for a in range(len(basis)):
        acc = None
        for b in range(len(basis)):
            if G[a][b] != 0:
                t = basis[b] * G[a][b]; acc = t if acc is None else acc + t
        if acc is not None:
            t = basis[a] * acc; out = t if out is None else out + t
    return out

def build_affine(C, segment, rates):
    nx = 6; names = ['x%d' % i for i in range(nx)] + (['t'] if segment else [])
    ctx = flint.fmpq_mpoly_ctx.get(names, 'degrevlex'); X = ctx.gens(); nv = len(names)
    one = ctx.from_dict({(0,) * nv: 1}); tau = X[6] if segment else None
    ta = [Fr(v) for v in C['theta_a']]; tb = [Fr(v) for v in C['theta_b']]
    tot = {}
    for k, key in enumerate('SEF'):
        tot[key] = one * q(ta[k]) + ((tau * q(tb[k] - ta[k])) if segment else 0 * one)
    sS, sE, sF = [Fr(v) for v in C['scales']]; ctr = Fr(C['centre']); gs = Fr(C['gscale']); cs = [Fr(v) for v in C['cscale']]
    assert min(sS, sE, sF, gs, *cs) > 0
    free = ['M', 'Mp', 'E', 'F', 'ME', 'MppF']; scal = {'M': sS, 'Mp': sS, 'Mpp': sS, 'ME': sE, 'MpE': sE, 'E': sE, 'F': sF, 'MppF': sF, 'MpF': sF}
    conc = {s: (X[i] + one * q(ctr)) * q(scal[s]) for i, s in enumerate(free)}
    # eliminated species from the conservation laws (checked by check_conservation)
    conc['MpE'] = tot['E'] - conc['E'] - conc['ME']
    conc['MpF'] = tot['F'] - conc['F'] - conc['MppF']
    conc['Mpp'] = tot['S'] - sum((conc[s] for s in CONS['S'] if s != 'Mpp'), 0 * one)
    dot = species_rates(conc, rates)
    f = [dot[s] * q(1 / (scal[s] * gs)) for s in free]            # dx/dt in time rescaled by gs > 0
    fb = [f[i] * q(1 / cs[i]) for i in range(nx)]
    gorder = ['M', 'Mp', 'E', 'F', 'ME', 'MppF', 'MpE', 'MpF', 'Mpp']
    g = [conc[s] * q(1 / scal[s]) for s in gorder]
    w = list(fb) + [X[j] * fb[i] for i in range(nx) for j in range(nx)]
    blocks = []
    if segment:
        for B in ((one - tau) * (one - tau), 2 * tau * (one - tau), tau * tau): blocks.append((w, B, 'B'))
        for gi in g:
            for b in (one - tau, tau): blocks.append((fb, b * gi, 'g'))
    else:
        blocks.append((w, one, '1'))
        for gi in g: blocks.append((fb, gi, 'g'))
    for i in range(9):
        for k in range(i, 9): blocks.append((fb, g[i] * g[k], 'gg'))
    return ctx, nx, f, fb, blocks, conc, tot

def build_ideal(C, rates):
    n = 6; ctx = flint.fmpq_mpoly_ctx.get(['x%d' % i for i in range(n)], 'degrevlex'); X = ctx.gens(); one = ctx.from_dict({(0,) * n: 1})
    S = Fr(C['S']); eps = Fr(C['eps']); c = Fr(C['c']); ET = eps * S; FT = c * ET; ctr = Fr(C['centre']); scale = Fr(C['scale']); assert scale > 0
    free = ['M', 'Mpp', 'ME', 'MpE', 'MppF', 'MpF']; scal = {'M': S, 'Mpp': S, 'Mp': S, 'ME': ET, 'MpE': ET, 'E': ET, 'MppF': FT, 'MpF': FT, 'F': FT}
    conc = {s: (X[i] + one * q(ctr)) * q(scal[s]) for i, s in enumerate(free)}
    conc['E'] = one * q(ET) - conc['ME'] - conc['MpE']; conc['F'] = one * q(FT) - conc['MppF'] - conc['MpF']
    conc['Mp'] = one * q(S) - sum((conc[s] for s in CONS['S'] if s != 'Mp'), 0 * one)
    dot = species_rates(conc, rates)
    f = [dot[s] * q(1 / (scal[s] * scale)) for s in free]
    gorder = ['M', 'Mpp', 'ME', 'MpE', 'MppF', 'MpF', 'E', 'F', 'Mp']; g = [conc[s] * q(1 / scal[s]) for s in gorder]
    w = list(f) + [X[j] * f[i] for i in range(n) for j in range(n)]
    blocks = [(w, one, '1')] + [(f, gi, 'g') for gi in g] + [(f, g[i] * g[k], 'gg') for i in range(9) for k in range(i, 9)]
    return ctx, n, f, f, blocks, conc, dict(S=one * q(S), E=one * q(ET), F=one * q(FT))

def verify(path, expect=None, rates_mode='paper'):
    t0 = time.time(); C = json.load(open(path)); res = dict(file=path.split('/')[-1], kind=C.get('kind'))
    check_conservation()
    rates_file = {k: Fr(v) for k, v in C['params'].items() if k in PAPER}
    res['rates_are_paper'] = all(rates_file[k] == PAPER[k] for k in PAPER) and len(rates_file) == 12
    rates = PAPER if rates_mode == 'paper' else rates_file
    kind = C.get('kind'); segment = kind == 'segment'
    if kind in ('segment', 'class-affine'):
        ctx, nx, f, fb, blocks, conc, tot = build_affine(C, segment, rates); Gs = C['G']
        res['theta'] = [C['theta_a'], C['theta_b']]
    elif kind == 'ideal':
        assert C.get('network', 'dfc') == 'dfc' and C['n'] == 6
        ctx, nx, f, fb, blocks, conc, tot = build_ideal(C, rates); Gs = [C['G0']] + C['G']
        S = Fr(C['S']); ET = Fr(C['eps']) * S; FT = Fr(C['c']) * ET; res['theta'] = [[str(S), str(ET), str(FT)]] * 2
    else:
        res['error'] = 'unsupported kind'; return res
    if expect is not None:
        th = [[Fr(v) for v in t] for t in res['theta']]; res['totals_match_expected'] = (th[0] == expect[:3] and th[1] == expect[3:])
    assert len(Gs) == len(blocks), (len(Gs), len(blocks))
    eta = q(C['eta']); res['eta_pos'] = bool(eta > 0); res['eta_float'] = float(Fr(C['eta']))
    nvars = len(ctx.gens())
    V = ctx.from_dict({tuple(m): q(cf) for m, cf in C['V']})
    # V must not depend on anything but x (and tau for segments): monomial length already = nvars
    R = ctx.from_dict({})
    for i in range(nx): R -= V.derivative(i) * f[i]
    for i in range(nx): R -= fb[i] * fb[i] * eta
    sym = True; pd = True; minpiv = None
    for (basis, mult, _), Graw in zip(blocks, Gs):
        G = [[q(v) for v in row] for row in Graw]
        assert len(G) == len(basis)
        for a in range(len(G)):
            for b in range(a + 1, len(G)):
                if G[a][b] != G[b][a]: sym = False
        ok, _k = ldl_pd(G); pd = pd and ok
        qf = quad(G, basis)
        if qf is not None: R -= mult * qf
    res['identity_exact'] = (R == 0); res['n_residual_terms'] = len(R.coeffs()) if R != 0 else 0
    res['grams_symmetric'] = sym; res['grams_pd'] = pd; res['n_grams'] = len(Gs)
    res['V_terms'] = len(C['V']); res['V_deg'] = max(sum(m[:nx]) for m, _ in C['V'])
    res['VERIFIED'] = bool(res['identity_exact'] and sym and pd and res['eta_pos'] and res['rates_are_paper'] and (expect is None or res['totals_match_expected']))
    res['seconds'] = round(time.time() - t0, 1)
    return res

if __name__ == '__main__':
    path = sys.argv[1]; expect = None; rm = 'paper'
    if '--expect' in sys.argv: expect = [Fr(v) for v in sys.argv[sys.argv.index('--expect') + 1].split(',')]
    if '--rates' in sys.argv: rm = sys.argv[sys.argv.index('--rates') + 1]
    print(json.dumps(verify(path, expect, rm)), flush=True)
