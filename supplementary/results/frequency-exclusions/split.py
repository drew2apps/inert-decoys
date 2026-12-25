"""G = (b5^2 - b6 b4) + t * Lam at a fold (t = -b6/d6 > 0), Lam = b5 d5 - b6 d4. Sign survey of the two parts
(computed) by (sgn b6, sgn d6) class, and coefficient sign counts."""
import sys, numpy as np, plib
net, X, LR, NS = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4])
S, a, b, d, m, i = plib.bd(net, X)
Q = b[m-1]**2 - b[m]*b[m-2]; L = b[m-1]*d[m-1] - b[m]*d[m-2]
for nm, f in (('Q=b5^2-b6b4', Q), ('Lam', L)):
    print(nm, 'terms', len(f), 'neg', sum(1 for c in f.coeffs() if c < 0))
Nm = plib.Num(net, X); nv = Nm.nv; rng = np.random.default_rng(9)
lg = rng.uniform(-LR, LR, size=(NS, nv)); lg[:, i] = 0; lg[:, -1] = 0
bb, dd = Nm.coeffs(lg)
b4, b5, b6, d4, d5, d6 = bb[:, m-2], bb[:, m-1], bb[:, m], dd[:, m-2], dd[:, m-1], dd[:, m]
q = (b5**2 - b6*b4) / (b5**2 + np.abs(b6*b4)); l = (b5*d5 - b6*d4) / (np.abs(b5*d5) + np.abs(b6*d4))
for s6 in (1, -1):
    for t6 in (1, -1):
        k = (np.sign(b6) == s6) & (np.sign(d6) == t6)
        print('  sgn b6', s6, 'sgn d6', t6, 'n', k.sum(), 'min Q', round(q[k].min(), 4), 'min Lam', round(l[k].min(), 4))
