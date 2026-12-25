# Modular identity check: sum of S0 slices (own flint products) == M*T - S*g evaluated with an independent
# numeric charpoly mod random 61-bit primes. Also records exact sign result. usage: modchk.py CERT.json NPRIMES NPTS SEED
import sys, json, time, random
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import build, numcp, flint
from math import comb
C13 = build.C13; VN = build.VN
d = json.loads(open(sys.argv[1]).read()); assert set(d) == {'target','vars','M','S'} and d['vars'] == VN
nprimes = int(sys.argv[2]); npts = int(sys.argv[3]); rng = random.Random(int(sys.argv[4]))
def P(dct): return {tuple(int(x) for x in k.split(',')): v for k, v in dct.items()}
Md = P(d['M']); Sd = {g: P(s) for g, s in d['S'].items()}; tgt = d['target']
primes = []
while len(primes) < nprimes:
    n = rng.randrange(1 << 60, 1 << 61) | 1
    while not flint.fmpz(n).is_prime(): n += 2
    primes.append(n)
pts = {p: [[rng.randrange(1, p) for _ in range(13)] for _ in range(npts)] for p in primes}
# ---------- numeric side (no flint mpoly) ----------
def pyeval(dct, x, p):
    s = 0
    for e, c in dct.items():
        m = c % p
        for xi, ei in zip(x, e):
            if ei: m = m*pow(xi, ei, p) % p
        s = (s + m) % p
    return s
def numeric(x, p):
    c0, c1, c3, c4, c5 = x[:5]; hs = x[5:]      # hMp hMpp hE hF hME hMpE hMppF hMpF
    def a(c2, hM): return numcp.a_modp([c0, c1, c2, c3, c4, c5], [hM] + hs, p)
    a00, a01, a10, a11, a20 = a(0, 0), a(0, 1), a(1, 0), a(1, 1), a(2, 0)
    inv = lambda u: pow(u % p, p-2, p)
    R1 = {k: (a10[k] - a00[k]) % p for k in range(1, 6)}
    for k in range(1, 6): assert (a20[k] - 2*a10[k] + a00[k]) % p == 0      # affine in c2
    Dh = {k: (a01[k] - a00[k])*inv(c0) % p for k in range(1, 6)}
    for k in range(1, 6): assert (a11[k] - a10[k]) % p == Dh[k]*(c0 + 1) % p  # D_k = (c0+c2) Dhat_k
    pm = lambda A, B: [sum(A[i]*B[j-i] for i in range(max(0, j-len(B)+1), min(j, len(A)-1)+1)) % p for j in range(len(A)+len(B)-1)]
    R1e = [R1[5], -R1[3], R1[1]]; Dho = [Dh[5], -Dh[3], Dh[1]]; ph = [-Dh[4], Dh[2]]; R1o = [R1[4], -R1[2]]
    w1 = pm(R1e, Dho); w2 = [0] + pm(ph, R1o)
    w = [(w1[j] - (w2[j] if j < len(w2) else 0)) % p for j in range(5)]
    # Qh(y) = D2^4 * W(x), x = (D4 + y)/D2 : evaluate polynomial in y by composing
    Q = [0]*5; base = [1]
    for j in range(5):
        if j: base = pm(base, [Dh[4], 1])
        f = w[j]*pow(Dh[2], 4-j, p) % p
        for i, b in enumerate(base): Q[i] = (Q[i] + f*b) % p
    T1 = (Dh[2]*R1[4] - R1[2]*Dh[4]) % p; V3 = (R1[3]*Dh[2] - 2*R1[1]*Dh[4]) % p
    N3 = -(R1[1]*Dh[4]**2 - R1[3]*Dh[4]*Dh[2] + R1[5]*Dh[2]**2) % p
    H3h = (Dh[2]*Dh[3]*Dh[4] - Dh[4]**2 - Dh[2]**2*Dh[5]) % p
    assert Q[0] == H3h*N3 % p                      # Qh0 = H3hat * N3
    assert Q[4] == R1[1]                           # Qh4 = R1_1
    assert T1 == Dh[2]*R1[2] % p * ((R1[4]*inv(R1[2]) - Dh[4]*inv(Dh[2])) % p) % p   # T1 = D2 R1_2 (z1 - z)
    tv = N3 if tgt == 'N3' else Q[int(tgt[2:])]
    return tv, {'T1': T1, 'V3': V3}
expect = {}
for p in primes:
    for i, x in enumerate(pts[p]):
        tv, gv = numeric(x, p)
        e = pyeval(Md, x, p)*tv
        for g in Sd: e -= pyeval(Sd[g], x, p)*gv[g]
        expect[(p, i)] = e % p
print('numeric side done', flush=True)
# ---------- symbolic side: S0 slices ----------
a, r, D, R1, Dh = build.build(verbose=False)
if len(sys.argv) > 5 and sys.argv[5] == 'symtamper':
    R1[2] = R1[2] + C13.gens()[1]*C13.gens()[9]   # planted builder error on the symbolic side only
if tgt == 'N3': T = -(R1[1]*Dh[4]**2 - R1[3]*Dh[4]*Dh[2] + R1[5]*Dh[2]**2)
else:
    k = int(tgt[2:]); T = build.Qh_from_w(build.leaf(R1, Dh), Dh, ks=(k,))[k]
gates = {'T1': Dh[2]*R1[4] - R1[2]*Dh[4], 'V3': R1[3]*Dh[2] - 2*R1[1]*Dh[4]}
M = C13.from_dict(Md); S = {g: C13.from_dict(s) for g, s in Sd.items()}
def split(pl, i):
    out = {}
    for m, c in zip(pl.monoms(), pl.coeffs()): out.setdefault(m[i], {})[m] = c
    return {e: C13.from_dict(v) for e, v in out.items()}
sv = 0
Ms, Ts = split(M, sv), split(T, sv); Ss = {g: split(S[g], sv) for g in S}; Gs = {g: split(gates[g], sv) for g in S}
emax = max(max(Ms) + max(Ts), *[max(Ss[g]) + max(Gs[g]) for g in S])
got = {key: 0 for key in expect}; nneg = 0; nt = 0; maxdeg = 0
nctx = {p: flint.nmod_mpoly_ctx.get(tuple(VN), modulus=p) for p in primes}
for e in range(emax+1):
    part = C13.from_dict({})
    for i, mi in Ms.items():
        if e-i in Ts: part += mi*Ts[e-i]
    for g in S:
        for i, si in Ss[g].items():
            if e-i in Gs[g]: part -= si*Gs[g][e-i]
    mons = part.monoms(); cs = part.coeffs(); nt += len(cs); nneg += sum(1 for c in cs if c < 0)
    if cs: maxdeg = max(maxdeg, part.total_degree())
    for p in primes:
        q = nctx[p].from_dict({m: int(c) % p for m, c in zip(mons, cs)})
        for i, x in enumerate(pts[p]): got[(p, i)] = (got[(p, i)] + int(q(*x))) % p
    del part, mons, cs
bad = [k for k in expect if expect[k] != got[k]]
print('target', tgt, 'S0 terms', nt, 'negative', nneg, 'total degree of S0', maxdeg)
print('primes', primes, 'points per prime', npts, 'mismatches', len(bad))
print('RESULT', 'OK' if (not bad and nneg == 0) else 'FAIL')
