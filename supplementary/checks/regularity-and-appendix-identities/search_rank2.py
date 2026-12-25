"""Random search: mass-action networks, n=3 species, at most bimolecular, rank 2, a positive conservation law,
non-autocatalytic (N_ij * y_ji <= 0 for all i,j), and a positive steady state with p0 < 0 (saddle).
Convex parameters: J = N diag(v) Y^T diag(h), v in ker N positive."""
import itertools, random, numpy as np, json, sys
from scipy.optimize import linprog
random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 1)
n = 3
cplx = [c for c in itertools.product(range(3), repeat=n) if 0 < sum(c) <= 2]
def ok_net(R):
    Y = np.array([r[0] for r in R]).T; Yp = np.array([r[1] for r in R]).T; N = Yp - Y
    if np.linalg.matrix_rank(N) != 2: return None
    if np.any(N * Y > 0): return None  # autocatalytic entry
    # positive conservation law: l > 0 with l^T N = 0
    res = linprog(np.zeros(n), A_eq=N.T, b_eq=np.zeros(len(R)), bounds=[(1, None)]*n)
    if res.status != 0: return None
    # positive flux in ker N
    res2 = linprog(np.zeros(len(R)), A_eq=N, b_eq=np.zeros(n), bounds=[(1, None)]*len(R))
    if res2.status != 0: return None
    return N, Y
def kerbasis(N):
    u, s, vt = np.linalg.svd(N); r = (s > 1e-9).sum(); return vt[r:].T
found = []
for trial in range(20000):
    m = random.randint(4, 6)
    R = []
    while len(R) < m:
        a, b = random.sample(cplx, 2)
        if (a, b) not in R: R.append((a, b))
    t = ok_net(R)
    if t is None: continue
    N, Y = t
    K = kerbasis(N)
    for _ in range(300):
        # random positive v in ker N via LP with random objective
        c = np.random.randn(len(R))
        res = linprog(c, A_eq=N, b_eq=np.zeros(n), bounds=[(np.exp(np.random.uniform(-3,3)), np.exp(np.random.uniform(3,6)))]*len(R))
        if res.status != 0: break
        v = res.x; h = np.exp(np.random.uniform(-4, 4, n))
        J = N @ np.diag(v) @ Y.T @ np.diag(h)
        ev = np.linalg.eigvals(J); ev = ev[np.argsort(np.abs(ev))][1:]  # drop the conservation zero
        p0 = np.real(np.prod(-ev))
        if p0 < -1e-6 * np.max(np.abs(ev))**2:
            found.append({'R': [[list(a), list(b)] for a, b in R]}); break
    if len(found) >= 8: break
print(len(found)); print(json.dumps(found))
