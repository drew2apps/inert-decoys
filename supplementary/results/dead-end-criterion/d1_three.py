"""D1: the criterion on the 3-site sequential distributive cycle (irreversible binding), NINE-style, + one dead end.
Floats, exploration (computed one implementation). Reports, per dead-end kind, the fraction of sampled base states at
which the root-locus criterion (n_0 != n_inf for some D* in a grid) holds, and the same for NINE for comparison."""
import sys, numpy as np, d1lib as L
sys.path.insert(0, '../../studies/dead-end-map'); import nets
from f1lib import build, rays_exhaustive
SP = ['M0', 'M1', 'M2', 'M3', 'E', 'F', 'M0E', 'M1E', 'M2E', 'M1F', 'M2F', 'M3F']
RX = []
for i in range(3):
    RX += [({f'M{i}': 1, 'E': 1}, {f'M{i}E': 1}), ({f'M{i}E': 1}, {f'M{i+1}': 1, 'E': 1})]
for i in range(3, 0, -1):
    RX += [({f'M{i}': 1, 'F': 1}, {f'M{i}F': 1}), ({f'M{i}F': 1}, {f'M{i-1}': 1, 'F': 1})]
def mk(sp_, rx):
    n, Y, N = build(sp_, rx); Y = np.array(Y, float); N = np.array(N, float)
    rays = rays_exhaustive([list(map(int, r)) for r in N], len(rx))
    R = np.array([[float(x) for x in ray] for ray in rays]).T
    U, S, _ = np.linalg.svd(N); s = int((S > 1e-9).sum())
    return dict(name='3site', sp=sp_, rx=rx, n=n, Y=Y, N=N, R=R, s=s, B=U[:, :s])
net = mk(SP, RX)
DEADS = [('M0', 'E'), ('M1', 'E'), ('M2', 'E'), ('M3', 'E'), ('M0', 'F'), ('M1', 'F'), ('M2', 'F'), ('M3', 'F'), ('E', 'F')]
nsamp = int(sys.argv[1]); rng = np.random.default_rng(int(sys.argv[2]))
Dgrid = np.logspace(-4, 8, 25)
hits = {f'{a}+{b}': 0 for a, b in DEADS}; hits_sad = dict(hits); nsad = 0; nrhp_hist = {}
for it in range(nsamp):
    x, v = L.sample_state(net, rng)
    p = L.charpoly_red(net, L.jac(net, x, v))[0]
    k = L.n_rhp(p); nrhp_hist[k] = nrhp_hist.get(k, 0) + 1
    sad = (k % 2 == 1); nsad += sad
    for a, b in DEADS:
        p_, r1 = L.aug_polys(net, x, v, a, b, 1.0); g = p_ - r1
        for Ds in Dgrid:
            n0, ninf = L.counts(p_, p_ / Ds - g)
            if n0 != ninf:
                hits[f'{a}+{b}'] += 1; hits_sad[f'{a}+{b}'] += sad; break
print('3-site samples', nsamp, 'base states with odd #RHP (saddle-type):', nsad, ' #RHP histogram', nrhp_hist)
for k in hits:
    print(f'{k:7s} criterion holds at {hits[k]:5d} states ({hits_sad[k]} of them saddle-type)')
