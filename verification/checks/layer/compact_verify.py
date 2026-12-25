"""Compact layer segment certificates.
Compact file: the statement data (rates, totals, scales, centre, degrees), a short eta, and every unknown z (V coefficients on the full
monomial list, upper-triangular Gram entries) as an integer numerator over 2^k.  The verifier
  (1) rebuilds the identity's linear system from the reaction network (compact_model, compact_lin),
  (2) chooses independent columns (V first) and rows by rref modulo a 62-bit prime (any choice is sound: only step 4 decides),
  (3) solves exactly for a correction delta on those columns that removes the residual of the rounded point,
  (4) checks EXACTLY: every coefficient equation of the identity holds, every Gram matrix is symmetric positive definite (LDL^T), eta > 0.
usage: compact_verify.py compress <orig.json> <out.json> <k> <eta_digits>  |  compact_verify.py verify <compact.json> [--mutate rate|theta|eta10|diag|post]"""
import sys, os, json, time, hashlib; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import flint
from fractions import Fraction as Fr
from compact_model import build, q
from compact_lin import unknowns, column_polys, rhs_poly, sparse_system
from compact_ldl import ldl_pd
PRIME = 4611686018427388039                      # 2^62 + 135 (prime; checked below)
META = ['rate_seg', 'params', 'theta_a', 'theta_b', 'scales', 'gscale', 'cscale', 'centre', 'D', 'dtau', 'tag', 'network', 'kind']
def compress(src, dst, k, digits):
    C = json.load(open(src)); M = build(C); cols = unknowns(M); Vd = {tuple(m): Fr(c) for m, c in C['V']}
    z = []
    for c in cols:
        if c[0] == 'V': z.append(Vd.get(tuple(c[1]), Fr(0)))
        else: z.append(Fr(C['G'][c[1]][c[2]][c[3]]))
    assert len(Vd) == sum(1 for v in Vd.values()) and all(tuple(m) in set(map(tuple, M['Vmon'])) for m in Vd)
    e = Fr(C['eta']); s = 10 ** (digits - 1 - int(f'{float(e):e}'.split('e')[1])); eta = Fr(int(e * s), s)       # rounded down
    assert 0 < eta <= e
    num = [int(round(v * 2 ** k)) for v in z]
    out = {m: C[m] for m in META if m in C}; out.update(format='compact-1', eta=str(eta), k=k, z=' '.join(map(str, num)), n_unknowns=len(num),
                                             source_sha256=hashlib.sha256(open(src, 'rb').read()).hexdigest())
    json.dump(out, open(dst, 'w')); print('wrote %s: %d bytes, eta %s (orig %.6g)' % (dst, os.path.getsize(dst), eta, float(e)))
def modp(x): return (int(x.p) % PRIME) * pow(int(x.q) % PRIME, -1, PRIME) % PRIME
def pivots_of_rref(R, rank, ncols):
    piv = []; j = 0
    for i in range(rank):
        while int(R[i, j]) == 0: j += 1
        piv.append(j); j += 1
    return piv
def verify(path, mutate=None, verbose=True):
    t0 = time.time(); C = json.load(open(path)); assert C['format'] == 'compact-1'
    M = build(C); cols = unknowns(M); eta = q(C['eta']); den = 2 ** int(C['k'])
    z = [flint.fmpq(int(s), den) for s in C['z'].split()]; assert len(z) == len(cols)
    # planted errors (controls): the verdict must be NOT VERIFIED
    if mutate == 'rate': C['params']['k2'] = '1/5'
    if mutate == 'theta': C['theta_b'][0] = str(Fr(C['theta_b'][0]) + Fr(1, 4))
    if mutate == 'eta10': C['eta'] = str(10 * Fr(C['eta']))
    if mutate == 'rsb': C['rate_seg']['b'] = '3/10'                              # rate box widened from [6/25,13/50] to [6/25,3/10]
    if mutate == 'diag':                                                           # first diagonal entry of the first Gram block made negative
        j0 = next(j for j, c in enumerate(cols) if c[0] == 'G' and c[2] == c[3]); z[j0] = -z[j0]
    if mutate in ('rate', 'theta', 'eta10', 'rsb'): M = build(C); eta = q(C['eta'])
    polys = column_polys(M); mons, rows, b = sparse_system(polys, rhs_poly(M, eta)); m, n = len(rows), len(cols)
    if verbose: print('system: %d equations, %d unknowns (%.0fs)' % (m, n, time.time() - t0), flush=True)
    # residual of the rounded point
    res = [b[i] - sum((cf * z[j] for j, cf in rows[i].items()), flint.fmpq(0)) for i in range(m)]
    # column preference: V coefficients first, then Gram diagonal entries, then off-diagonal entries
    order = [j for j, c in enumerate(cols) if c[0] == 'V'] + [j for j, c in enumerate(cols) if c[0] == 'G' and c[2] == c[3]] + \
            [j for j, c in enumerate(cols) if c[0] == 'G' and c[2] != c[3]]
    pos = {j: t for t, j in enumerate(order)}
    flat = [0] * (m * n)
    for i, r in enumerate(rows):
        for j, cf in r.items(): flat[i * n + pos[j]] = modp(cf)
    Rm, rank = flint.nmod_mat(m, n, flat, PRIME).rref(); del flat
    P = [order[t] for t in pivots_of_rref(Rm, rank, n)]; del Rm
    flatT = [0] * (rank * m)
    for i, r in enumerate(rows):
        for t, j in enumerate(P):
            if j in r: flatT[t * m + i] = modp(r[j])
    RT, rank2 = flint.nmod_mat(rank, m, flatT, PRIME).rref(); del flatT
    Rw = pivots_of_rref(RT, rank2, m); del RT
    if verbose: print('rank mod p: %d (rows %d), %d of the pivot columns are V coefficients (%.0fs)' % (rank, rank2, sum(cols[j][0] == 'V' for j in P), time.time() - t0), flush=True)
    A = flint.fmpq_mat(rank, rank, [rows[i].get(j, 0) for i in Rw for j in P]); B = flint.fmpq_mat(rank, 1, [res[i] for i in Rw])
    d = A.solve(B, algorithm='dixon')
    for t, j in enumerate(P): z[j] += d[t, 0]
    if mutate == 'post': z[0] += flint.fmpq(1, 2 ** 200)                          # tiny error after the exact correction
    dmax = max(abs(float(d[t, 0])) for t in range(rank)); dG = max([abs(float(d[t, 0])) for t, j in enumerate(P) if cols[j][0] == 'G'] or [0])
    if verbose: print('exact correction: max |delta| %.3g, on Gram entries %.3g (%.0fs)' % (dmax, dG, time.time() - t0), flush=True)
    # exact checks on ALL equations
    ident = all(b[i] == sum((cf * z[j] for j, cf in rows[i].items()), flint.fmpq(0)) for i in range(m))
    Gs = {}
    for j, c in enumerate(cols):
        if c[0] == 'G': Gs.setdefault(c[1], {})[(c[2], c[3])] = z[j]
    pd = 0
    for kk, (basis, mult) in enumerate(M['blocks']):
        nb = len(basis); G = [[Fr(int(Gs[kk][(min(a, b_), max(a, b_))].p), int(Gs[kk][(min(a, b_), max(a, b_))].q)) for b_ in range(nb)] for a in range(nb)]
        pd += ldl_pd(G)
    ok = ident and pd == len(M['blocks']) and eta > 0
    h = hashlib.sha256(' '.join(str(v) for v in z).encode()).hexdigest()
    print('%s: identity exact on all %d equations: %s | Gram PD %d/%d | eta = %s > 0 | %s | corrected-certificate sha256 %s | %.0fs'
          % (C['tag'], m, ident, pd, len(M['blocks']), C['eta'], 'VERIFIED' if ok else 'NOT VERIFIED', h[:16], time.time() - t0), flush=True)
    return ok
if __name__ == '__main__':
    assert flint.fmpz(PRIME).is_prime()
    if sys.argv[1] == 'compress': compress(sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]))
    else:
        mut = sys.argv[sys.argv.index('--mutate') + 1] if '--mutate' in sys.argv else None
        verify(sys.argv[2], mutate=mut)
