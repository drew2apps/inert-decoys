"""Published Markevich (BIOMD0000000026): exact Hurwitz positivity of the CLAMPED polynomial r_X over all positive
steady states (check `markevich-no-hopf`'s free coordinates m, e, f; published constants). If H_1..H_8 of r_X all have only positive
coefficients, the clamped network is Hurwitz-stable at every positive steady state, so nR(r_X) = 0; with check `markevich-no-hopf`
(H_1..H_7 of p positive => saddles have nR(p) = 1) Theorem N gives: at every saddle, an inert decoy on X yields an
imaginary pair. Usage: python3 -I g_mk.py X (X in M_MKP3, Mp_MAPKK, Mp_MKP3, ...)"""
import sys, os, json, time
H0 = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H0, '..', '..', 'results/markevich-no-hopf'))
import flint
from symb import exact_params
from rmodel import SP, RX, KNAMES, Y, N
Xname = sys.argv[1]
d = exact_params({})
ctx = flint.fmpq_mpoly_ctx.get(('m', 'e', 'f'), 'degrevlex'); m, e, f = ctx.gens()
q = lambda r: flint.fmpq(r.numerator, r.denominator); D = {k: q(v) for k, v in d.items()}
M = m * f * f; E = e; F = f
ME = D['k1'] * M * E / q(d['k_1'] + d['k2']); MpF = D['k2'] * ME / D['h5']
Mp = (MpF * q((d['h_4'] + d['h5']) / d['h4'])) / f
MpE = D['k3'] * Mp * E / q(d['k_3'] + d['k4']); MppF = D['k4'] * MpE / D['h2']
Mpp = (MppF * q((d['h_1'] + d['h2']) / d['h1'])) / f
Xd = (D['h2'] * MppF + D['h_3'] * Mp * F) / D['h3']; MF = (D['h5'] * MpF + D['h_6'] * M * F) / D['h6']
v = dict(M=M, Mp=Mp, Mpp=Mpp, MAPKK=E, MKP3=F, M_MAPKK=ME, Mp_MAPKK=MpE, Mpp_MKP3=MppF, Mp_MKP3_dep=Xd, Mp_MKP3=MpF, M_MKP3=MF)
x = [v[s] for s in SP]; k = [D[n] for n in KNAMES]; n = len(SP); zero = ctx.from_dict({}); one = ctx.from_dict({(0, 0, 0): 1})
for i in range(n):  # exact steady state
    acc = zero
    for j in range(len(RX)):
        if N[i, j] == 0: continue
        r = k[j]
        for s in range(n):
            if Y[j, s]: r = r * x[s]
        acc = acc + int(N[i, j]) * r
    assert acc == 0
Jf = [[zero for _ in range(n)] for _ in range(n)]
for j in range(len(RX)):
    reac = [s for s in range(n) if Y[j, s]]
    for s in reac:
        dv = k[j] * int(Y[j, s])
        for o in reac:
            dv = dv * (x[o] ** (int(Y[j, o]) - (1 if o == s else 0)))
        for i in range(n):
            if N[i, j]: Jf[i][s] = Jf[i][s] + int(N[i, j]) * dv
ix = SP.index(Xname) if Xname != 'core' else -1
A = [[Jf[a][b] for b in range(n) if b != ix] for a in range(n) if a != ix]
def berk(A):
    p = [one, -A[0][0]]
    for r in range(1, len(A)):
        Rw = A[r][:r]; Cl = [A[i][r] for i in range(r)]; a = A[r][r]; Ar = [row[:r] for row in A[:r]]
        col = [one, -a]; vec = Cl
        for t in range(r):
            col.append(-sum((Rw[i] * vec[i] for i in range(r)), zero))
            vec = [sum((Ar[i][jj] * vec[jj] for jj in range(r)), zero) for i in range(r)]
        p = [sum((col[i - jj] * p[jj] for jj in range(len(p)) if 0 <= i - jj < len(col)), zero) for i in range(r + 2)]
    return p
t0 = time.time(); p = berk(A)
nz = 0
while p[len(p) - 1 - nz] == 0: nz += 1
a = p[:len(p) - nz]; nn = len(a) - 1
print(Xname, 'clamped charpoly', time.time() - t0, 's; zero roots', nz, 'reduced degree', nn, 'coef terms', [len(c) for c in a],
      'neg', [sum(1 for _, cf in c.terms() if cf < 0) for c in a], flush=True)
def Hk(kk):
    Mx = [[(a[2 * (j + 1) - (i + 1)] if 0 <= 2 * (j + 1) - (i + 1) <= nn else zero) for j in range(kk)] for i in range(kk)]
    prev = one; sign = 1
    for c in range(kk - 1):
        if Mx[c][c] == 0:
            sw = next((r for r in range(c + 1, kk) if Mx[r][c] != 0), None)
            if sw is None: return zero
            Mx[c], Mx[sw] = Mx[sw], Mx[c]; sign = -sign
        for i in range(c + 1, kk):
            for j in range(c + 1, kk):
                Mx[i][j] = (Mx[i][j] * Mx[c][c] - Mx[i][c] * Mx[c][j]) / prev
        prev = Mx[c][c]
    return sign * Mx[kk - 1][kk - 1]
out = dict(X=Xname, zero_roots=nz, degree=nn, coef_neg=[sum(1 for _, cf in c.terms() if cf < 0) for c in a], H=[])
for kk in range(1, nn):
    t0 = time.time(); h = Hk(kk); neg = sum(1 for _, cf in h.terms() if cf < 0)
    out['H'].append(dict(k=kk, terms=len(h), neg=neg)); print('H%d terms %d neg %d (%.1fs)' % (kk, len(h), neg, time.time() - t0), flush=True)
out['all_positive'] = all(c == 0 for c in out['coef_neg']) and all(h['neg'] == 0 and h['terms'] > 0 for h in out['H'])
out['note'] = 'H_n = a_n * H_(n-1); for core, a_n (= p0) changes sign (saddles) so only H_1..H_(n-1) are tested'
print(json.dumps(out))
json.dump(out, open(os.path.join(H0, 'mk_clamped_%s.json' % Xname), 'w'), indent=1)
