"""Face inequalities of DFC (Proposition "face"): the six positivity certificates.

For a certificate (M, S_g) of a target T with gates g (certs/dfc_face/NAME.json):
 (1) exact: S0 := M*T - sum_g S_g*(sign_g*g) is formed with python-flint from targets and gates rebuilt from the
     reaction list (lib/dfc_face.py, builder 1); M is nonzero, M and every S_g have no negative coefficient, and the
     coefficients of S0 are read out one by one and must all be >= 0.
 (2) independent of flint arithmetic: at random points modulo three primes of about 2^61, T and the gates are computed
     by builder 2 (numeric characteristic polynomial mod p, lib/dfc_face_modp.py), M, S_g and S0 by plain-Python
     evaluation of their coefficient lists, and M*T - sum S_g*g - S0 must vanish.
 Then on the region where every gate is >= 0, M*T >= 0 with M > 0, so T >= 0.
Planted controls (each must FAIL): gateflip (use -GB0), dropS (drop S_GB0), halfM (halve M), corruptS0 (one S0
coefficient + 1: the modular identity must fail), target2 (lower T at one monomial by just enough to create one
negative coefficient), bumpS2 (raise one S_GB0 coefficient by just enough to overshoot one positive term).
usage: python3 -I face_certificates.py NAME [--plant P] [--npts K]
"""
import sys, os, json, random
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
from lib import dfc_face as F, dfc_face_modp as FM, runinfo as RI
from lib.polyeval import eval_mod, eval_flint_points_mod, PRIMES
args = sys.argv[1:]
name = args[0]
plant = args[args.index('--plant') + 1] if '--plant' in args else None
npts = int(args[args.index('--npts') + 1]) if '--npts' in args else 3
cert = json.load(open(os.path.join(ROOT, 'certs', 'dfc_face', name + '.json')))
assert cert['variables'] == F.V10
tname, gsign = cert['target'], dict(cert['gates'])
P = F.derive(need=(tname,)); ctx = P['ctx']
T = P[tname]
gates = {g: P[g] for g in gsign}
M = F.poly_from_json(ctx, cert['M']); S = {g: F.poly_from_json(ctx, s) for g, s in cert['S'].items()}
RI.log('target %s: %d terms; M %d terms; S %s' % (tname, len(T), len(M), {g: len(s) for g, s in S.items()}))
rng = random.Random(7)
tshift = None          # (monomial, amount) subtracted from T by a planted control
if plant == 'gateflip':
    gsign['GB0'] = -gsign['GB0']
elif plant == 'dropS':
    S['GB0'] = ctx.from_dict({})
elif plant == 'halfM':
    M = ctx.from_dict({tuple(int(e) for e in m): int(c) // 2 for m, c in zip(M.monoms(), M.coeffs())})
mc = [int(c) for c in M.coeffs()]
okM = len(mc) > 0 and all(c >= 0 for c in mc)
okS = all(all(int(c) >= 0 for c in s.coeffs()) for s in S.values())
S0 = M * T
for g, s in S.items():
    S0 = S0 - s * (gsign[g] * gates[g])
if plant == 'target2':      # lower T at one monomial so that exactly one coefficient of S0 becomes negative
    m0 = tuple(int(e) for e in M.monomial(0)); mc0 = int(M.coefficient(0))
    tm = tuple(int(e) for e in T.monomial(rng.randrange(len(T))))
    land = tuple(a + b for a, b in zip(m0, tm)); amt = int(S0[land]) // mc0 + 1
    T = T - ctx.from_dict({tm: amt}); S0 = S0 - M * ctx.from_dict({tm: amt}); tshift = (tm, amt)
elif plant == 'bumpS2':     # raise S_GB0 at one monomial so that it overshoots one positive term of S0
    G = gates['GB0']
    j = next(i for i in range(len(G)) if int(G.coefficient(i)) * gsign['GB0'] > 0)
    gm, gc = tuple(int(e) for e in G.monomial(j)), int(G.coefficient(j))
    sm = tuple(int(e) for e in S['GB0'].monomial(rng.randrange(len(S['GB0']))))
    land = tuple(a + b for a, b in zip(sm, gm)); amt = int(S0[land]) // abs(gc) + 1
    bump = ctx.from_dict({sm: amt}); S['GB0'] = S['GB0'] + bump; S0 = S0 - bump * (gsign['GB0'] * G)
neg = 0
for c in S0.coeffs():
    if c < 0:
        neg += 1
n0 = len(S0)
RI.log('S0: %d terms, %d negative; M >= 0: %s; S_g >= 0: %s' % (n0, neg, okM, okS))
adj = {rng.randrange(n0): 1} if plant == 'corruptS0' else None
del P, T, gates
Mm = M.monoms()
Sm = {g: (s.monoms(), [int(c) for c in s.coeffs()]) for g, s in S.items()}
rngp = random.Random(20261223 + sum(map(ord, name)))
pts = []
for p in PRIMES:
    for _ in range(npts):
        pts.append(({v: rngp.randrange(1, p) for v in F.V10}, p))
s0vals = eval_flint_points_mod(S0, [([pt[v] for v in F.V10], p) for pt, p in pts], adjust=adj)
del S0
modok = True; npt = 0
for (pt, p), s0v in zip(pts, s0vals):
    xs = [pt[v] for v in F.V10]
    val = FM.values(pt, p)
    tv = val[tname]
    if tshift:
        tv = (tv - eval_mod([tshift[0]], [tshift[1]], xs, p)) % p
    lhs = eval_mod(Mm, mc, xs, p) * tv
    for g, (sm, sc) in Sm.items():
        lhs -= eval_mod(sm, sc, xs, p) * gsign[g] * val[g]
    lhs -= s0v
    npt += 1
    if lhs % p:
        modok = False
RI.log('modular identity at %d points (builder 2 targets): %s' % (npt, modok))
RI.finish(okM and okS and neg == 0 and modok, cert=name, target=tname, S0_terms=n0, S0_negative=neg,
          modular_identity=modok, plant=plant)
