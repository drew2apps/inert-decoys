"""earlier study `inert-binder-certified-hopf` (c): numerical search for unstable eigenvalue pairs in n-site sequential distributive cycles.
Reuses earlier D1 tools (d1lib) for J, rays, char polys."""
import sys, os, json, numpy as np
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(H, '..', 'dead-end-criterion')); sys.path.insert(0, os.path.join(H, '..', 'studies/dead-end-map'))
import d1lib as L
from f1lib import build, rays_exhaustive

def nsite(n, rev=False, deads=()):
    sp = [f'M{i}' for i in range(n+1)] + ['E', 'F'] + [f'M{i}E' for i in range(n)] + [f'M{i}F' for i in range(1, n+1)]
    rx = []
    for i in range(n):
        rx += [({f'M{i}': 1, 'E': 1}, {f'M{i}E': 1}), ({f'M{i}E': 1}, {f'M{i+1}': 1, 'E': 1})]
        if rev: rx.append(({f'M{i}E': 1}, {f'M{i}': 1, 'E': 1}))
    for i in range(n, 0, -1):
        rx += [({f'M{i}': 1, 'F': 1}, {f'M{i}F': 1}), ({f'M{i}F': 1}, {f'M{i-1}': 1, 'F': 1})]
        if rev: rx.append(({f'M{i}F': 1}, {f'M{i}': 1, 'F': 1}))
    for a, b in deads:
        for z in (a, b):
            if z not in sp: sp.append(z)      # new species (scaffold / inhibitor) with its own total
        d = f'D_{a}{b}'; sp.append(d); rx += [({a: 1, b: 1}, {d: 1}), ({d: 1}, {a: 1, b: 1})]
    return mk(sp, rx, f'{n}site{"R" if rev else ""}{"+"+",".join(a+b for a,b in deads) if deads else ""}')

def mk(sp, rx, name):
    n_, Y, N = build(sp, rx); Y = np.array(Y, float); N = np.array(N, float)
    rays = rays_exhaustive([list(map(int, r)) for r in N], len(rx))
    R = np.array([[float(x) for x in ray] for ray in rays]).T
    U, S, _ = np.linalg.svd(N); s = int((S > 1e-9).sum())
    return dict(name=name, sp=sp, rx=rx, n=n_, Y=Y, N=N, R=R, s=s, B=U[:, :s])

def eig(net, x, v):
    Jr = net['B'].T @ L.jac(net, x, v) @ net['B']
    return np.linalg.eigvals(Jr)

def score(ev):
    """number of RHP eigenvalues and max real part among non-real eigenvalues"""
    nr = int((ev.real > 1e-9 * np.abs(ev).max()).sum())
    cx = ev[np.abs(ev.imag) > 1e-9 * np.abs(ev).max()]
    return nr, (cx.real.max() / np.abs(ev).max() if len(cx) else -np.inf)

def run(net, nsamp, seed, lo=-3, hi=3):
    rng = np.random.default_rng(seed); hist = {}; best = -np.inf; ex = None
    for _ in range(nsamp):
        x, v = L.sample_state(net, rng, lo, hi)
        nr, cr = score(eig(net, x, v)); hist[nr] = hist.get(nr, 0) + 1
        if cr > best: best, ex = cr, (x.tolist(), v.tolist())
    return hist, best, ex

if __name__ == '__main__':
    n, rev, ns, seed = int(sys.argv[1]), sys.argv[2] == 'R', int(sys.argv[3]), int(sys.argv[4])
    deads = [tuple(p.split('+')) for p in sys.argv[5:]]
    net = nsite(n, rev, deads)
    hist, best, ex = run(net, ns, seed)
    print(net['name'], 'rays', net['R'].shape[1], 's', net['s'], 'RHP hist', dict(sorted(hist.items())), 'best rel Re(complex)', best)
