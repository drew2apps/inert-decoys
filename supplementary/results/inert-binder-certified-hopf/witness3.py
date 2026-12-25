"""earlier X (c): find a 3-site distributive (irreversible-binding) state with an unstable complex pair; certify the
RHP count exactly (rational J, Routh array over Q); save witness."""
import sys, json, numpy as np, flint
from fractions import Fraction as Fr
import nsite as NS, d1lib as L
n, rev, seed = int(sys.argv[1]), sys.argv[2] == 'R', int(sys.argv[3])
net = NS.nsite(n, rev); rng = np.random.default_rng(seed)
best = None
for _ in range(20000):
    x, v = L.sample_state(net, rng)
    ev = NS.eig(net, x, v)
    cx = ev[(np.abs(ev.imag) > 1e-6*abs(ev).max()) & (ev.real > 0)]
    if len(cx) and (ev.real > 0).sum() == 2:
        sc = cx.real.max()/abs(cx[0])
        if best is None or sc > best[0]: best = (sc, x, v)
sc, x, v = best
def rat(a): return Fr(float(f'{a:.6g}')).limit_denominator(10**12)
xq = [rat(a) for a in x]
Y, N = net['Y'], net['N']
mon = [np.prod([xq[i]**int(Y[i, j]) for i in range(net['n'])]) for j in range(len(net['rx']))]
vq = [rat(a) for a in v]; kq = [vq[j]/mon[j] for j in range(len(vq))]
# exact steady-state residual
f = [sum(int(N[i, j])*kq[j]*mon[j] for j in range(len(kq))) for i in range(net['n'])]
assert all(fi == 0 for fi in f), 'residual nonzero'
J = [[sum(int(N[i, j])*kq[j]*mon[j]*int(Y[l, j])/xq[l] for j in range(len(kq))) for l in range(net['n'])] for i in range(net['n'])]
M = flint.fmpq_mat(net['n'], net['n'], [flint.fmpq(a.numerator, a.denominator) for r in J for a in r])
cp = M.charpoly(); co = [cp[i] for i in range(cp.degree()+1)]
k0 = next(i for i, c in enumerate(co) if c != 0); co = co[k0:]   # p(lam) = cp/lam^(n-s)
assert len(co)-1 == net['s'], (len(co)-1, net['s'])
a = co[::-1]                      # highest first
# Routh array exact
rows = [a[0::2], a[1::2]]
while len(rows) < len(a):
    r1, r2 = rows[-2], rows[-1] + [flint.fmpq(0)]*(len(rows[-2])-len(rows[-1]))
    assert r2[0] != 0, 'Routh zero pivot'
    nr = [(r2[0]*r1[i+1] - r1[0]*r2[i+1])/r2[0] for i in range(len(r1)-1)]
    rows.append(nr if nr else [flint.fmpq(0)])
first = [r[0] for r in rows]; sgn = [1 if c > 0 else -1 for c in first]
nrhp = sum(1 for i in range(len(sgn)-1) if sgn[i] != sgn[i+1])
print(net['name'], 'exact RHP count (Routh, Q):', nrhp, ' float eig max Re/|lam|:', sc)
json.dump(dict(net=net['name'], species=net['sp'], reactions=[[list(a.items()), list(b.items())] for a, b in net['rx']],
               x=[str(a) for a in xq], k=[str(a) for a in kq], exact_rhp=nrhp), open(f'witness_{net["name"]}.json', 'w'), indent=1)
