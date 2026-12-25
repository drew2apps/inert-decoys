"""N2 > 0 on {b6 > 0, d6 < 0} (X = M; h_X eliminated), Positivstellensatz with nonnegative-coefficient multipliers:
 s0 * N2 - s1 * b6 - s2 * (-d6) - s3 * b6 * (-d6) = P, s_i >= 0, s0 != 0, P >= 0 coefficientwise.
On the region the right side is > 0 (if P != 0 or some s_i b6.. term is nonzero), so N2 > 0.
Multiplier supports: s0 = monomials of bidegree (k, k'); s1, s2, s3 = all monomials m with m * (monomial of the
generator) in the support of s0 * N2 (divisibility), i.e. the only monomials that can cancel something.
usage: METHOD=highs-ipm python3 lp_n2b.py NET X kh kc"""
import os, sys, time, pickle, itertools, numpy as np, scipy.sparse as sps
from scipy.optimize import linprog
import plib
net, X, kh, kc = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
S, a, b, d, m, i = plib.bd(net, X)
N2 = b[m] * b[m - 2] * d[m] - b[m] ** 2 * d[m - 2] + b[m] * b[m - 1] * d[m - 1] - d[m] * b[m - 1] ** 2
gens = [N2, b[m], -d[m], -b[m] * d[m]]
nv = S['ctx'].nvars(); hidx = [k for k in range(len(S['hn'])) if k != i]; cidx = [len(S['hn']) + j for j in range(len(S['cn']))]
def bihom(kh, kc):
    out = []
    for ch in itertools.combinations_with_replacement(hidx, kh):
        for cc in itertools.combinations_with_replacement(cidx, kc):
            e = [0] * nv
            for v in ch + cc: e[v] += 1
            out.append(tuple(e))
    return out
E0 = [np.array(g.monoms(), dtype=np.int64) for g in gens]; C0 = [np.array([int(c) for c in g.coeffs()], float) for g in gens]
M0 = bihom(kh, kc)
target = set()
for mon in M0:
    for e in E0[0] + np.array(mon): target.add(e.tobytes())
Ms = [M0]
for j in (1, 2, 3):
    sup = set()
    for tb in target:
        t = np.frombuffer(tb, dtype=np.int64)
        D = t - E0[j]
        for r in np.where((D >= 0).all(1))[0]: sup.add(D[r].tobytes())
    Ms.append([tuple(np.frombuffer(x, dtype=np.int64)) for x in sup])
print(net, X, 'N2 terms', len(N2), 'multiplier sizes', [len(M) for M in Ms], flush=True)
idx = {}; rows = []; cols = []; vals = []; cj = 0; labels = []
for j, M in enumerate(Ms):
    sgn = 1.0 if j == 0 else -1.0
    for mon in M:
        for e, c in zip(E0[j] + np.array(mon, dtype=np.int64), C0[j]):
            r = idx.setdefault(e.tobytes(), len(idx)); rows.append(r); cols.append(cj); vals.append(sgn * c)
        labels.append((j, mon)); cj += 1
A = sps.csr_matrix((vals, (rows, cols)), shape=(len(idx), cj)); nrow, ncol = A.shape
rs = np.asarray(abs(A).max(1).todense()).ravel(); rs[rs == 0] = 1; As = sps.diags(1 / rs) @ A
ns0 = len(Ms[0])
hit = np.asarray((abs(A[:, :ns0]).sum(1) > 0)).ravel().astype(float)
Aub = sps.hstack([-As, sps.csr_matrix(hit.reshape(-1, 1))]).tocsr()          # coef >= delta on rows hit by s0*N2
Aeq = np.zeros((1, ncol + 1)); Aeq[0, :ns0] = 1
c = np.zeros(ncol + 1); c[-1] = -1
t0 = time.time()
res = linprog(c, A_ub=Aub, b_ub=np.zeros(nrow), A_eq=Aeq, b_eq=[1.0], bounds=[(0, None)] * ncol + [(None, 1.0)],
              method=os.environ.get('METHOD', 'highs-ipm'), options=dict(time_limit=int(os.environ.get('TL', '2400'))))
print(net, X, 'N2b kh', kh, 'kc', kc, 'rows', nrow, 'cols', ncol, 'status', res.status, 'delta',
      None if res.x is None else res.x[-1], round(time.time() - t0, 1), 's', flush=True)
if res.status == 0:
    pickle.dump(dict(x=res.x, labels=labels, net=net, X=X, kh=kh, kc=kc), open(f'lpn2b_{net}_{X}_{kh}_{kc}.pkl', 'wb'))
