# Verify a leaf (III) certificate (M, S) of Prop. B.10 (DFC_R) with own polynomials: S0 := M*target - sum S_g*g, exact signs (sliced).
# usage: python3 -I certchk.py CERT.json [nslice_var] [mutant]
import sys, json, time, random
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import build, flint
C13 = build.C13; VN = build.VN
cert_path = sys.argv[1]; mutant = sys.argv[3] if len(sys.argv) > 3 else ''
raw = open(cert_path).read()
d = json.loads(raw)                      # plain JSON only
assert set(d) == {'target', 'vars', 'M', 'S'} and d['vars'] == VN
def P(dct):
    out = {}
    for k, v in dct.items():
        assert isinstance(v, int)
        e = tuple(int(x) for x in k.split(',')); assert len(e) == 13 and min(e) >= 0
        out[e] = v
    return out
Md = P(d['M']); Sd = {g: P(s) for g, s in d['S'].items()}
t0 = time.time()
a, r, D, R1, Dh = build.build(verbose=False)
tgt = d['target']
def target_poly(name):
    if name == 'N3':
        return -(R1[1]*Dh[4]**2 - R1[3]*Dh[4]*Dh[2] + R1[5]*Dh[2]**2)
    k = int(name[2:]); w = build.leaf(R1, Dh); return build.Qh_from_w(w, Dh, ks=(k,))[k]
gates = {'T1': Dh[2]*R1[4] - R1[2]*Dh[4], 'V3': R1[3]*Dh[2] - 2*R1[1]*Dh[4]}
T = target_poly(tgt)
# ---- mutants (planted errors) ----
rng = random.Random(11)
if mutant == 'target':      # T - 1e9 * (a random monomial of T)
    m0 = T.monoms()[len(T)//2]; T = T - 10**9*C13.from_dict({m0: 1})
elif mutant == 'Sx':        # one S coefficient x 10^6
    g = next(iter(Sd)); k0 = sorted(Sd[g])[len(Sd[g])//2]; Sd[g][k0] *= 10**6
elif mutant == 'Sdrop':     # drop largest S term
    g = next(iter(Sd)); k0 = max(Sd[g], key=lambda k: Sd[g][k]); del Sd[g][k0]
elif mutant == 'gate':      # flip sign of one positive gate monomial
    g = next(iter(Sd)); G = gates[g]; mons = [m for m, c in zip(G.monoms(), G.coeffs()) if c < 0]
    m0 = mons[0]; c0 = G.coefficient(G.monoms().index(m0)) if False else dict(zip(G.monoms(), G.coeffs()))[m0]
    gates[g] = G - 2*c0*C13.from_dict({m0: 1})
elif mutant == 'Wsign':     # wrong statement: + x*phat*R1o instead of -
    R1n = dict(R1); R1n[4] = -R1[4]; R1n[2] = -R1[2]
    w = build.leaf(R1n, Dh)
    if tgt.startswith('Qh'): k = int(tgt[2:]); T = build.Qh_from_w(w, Dh, ks=(k,))[k]
    else: T = T + C13.gens()[0]*0 - 10**12*C13.from_dict({T.monoms()[0]: 1})
elif mutant == 'R1tamper':  # perturb the builder: R1_4 gets +hE*c0 (a "wrong reaction" style error)
    R1[4] = R1[4] + C13.gens()[0]*C13.gens()[7]
    T = target_poly(tgt); gates = {'T1': Dh[2]*R1[4] - R1[2]*Dh[4], 'V3': R1[3]*Dh[2] - 2*R1[1]*Dh[4]}
M = C13.from_dict(Md); S = {g: C13.from_dict(s) for g, s in Sd.items()}
ok = True
mc = M.coeffs(); ok &= (len(mc) > 0 and min(mc) > 0); print('M terms', len(mc), 'all >0:', min(mc) > 0)
for g, s in S.items():
    sc = s.coeffs(); print('S[%s] terms' % g, len(sc), 'all >0:', min(sc) > 0); ok &= min(sc) > 0
print('target', tgt, 'terms', len(T), 'neg', sum(1 for c in T.coeffs() if c < 0), round(time.time()-t0, 1), 's')
# ---- sliced S0 by exponent of variable sv ----
sv = int(sys.argv[2]) if len(sys.argv) > 2 else -1
def split(p, i):
    out = {}
    for m, c in zip(p.monoms(), p.coeffs()): out.setdefault(m[i], {})[m] = c
    return {e: C13.from_dict(v) for e, v in out.items()}
nterms = 0; nneg = 0; minc = None
if sv < 0:
    S0 = M*T
    for g in S: S0 -= S[g]*gates[g]
    cs = S0.coeffs(); nterms = len(cs); nneg = sum(1 for c in cs if c < 0); minc = min(cs)
    s0_parts = [S0]
else:
    Ms = split(M, sv); Ts = split(T, sv)
    Ss = {g: split(S[g], sv) for g in S}; Gs = {g: split(gates[g], sv) for g in S}
    emax = max(Ms) + max(Ts)
    for g in S: emax = max(emax, max(Ss[g]) + max(Gs[g]))
    s0_parts = []
    for e in range(emax+1):
        part = C13.from_dict({})
        for i, mi in Ms.items():
            if e-i in Ts: part += mi*Ts[e-i]
        for g in S:
            for i, si in Ss[g].items():
                if e-i in Gs[g]: part -= si*Gs[g][e-i]
        cs = part.coeffs(); nterms += len(cs); ng = sum(1 for c in cs if c < 0); nneg += ng
        if cs: minc = min(cs) if minc is None else min(minc, min(cs))
        print('  slice', e, 'terms', len(cs), 'neg', ng, flush=True)
        s0_parts.append(part if len(sys.argv) > 4 and sys.argv[4] == 'keep' else None)
        del part, cs
print('S0 terms', nterms, 'negative', nneg, 'min coeff sign', (minc > 0) if minc is not None else None)
ok &= (nneg == 0)
print('RESULT', 'OK' if ok else 'FAIL', tgt, mutant or '-', round(time.time()-t0, 1), 's')
