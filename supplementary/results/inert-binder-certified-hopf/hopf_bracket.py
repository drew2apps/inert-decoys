"""earlier X (c): exact (rational) bracket of a Hopf point in an n-site sequential distributive cycle.
Steady states parametrised exactly by (x > 0, c > 0): v = R c (R integer extreme rays), k_j = v_j / x^{y_j}.
Along the segment (x,c)(t) = (1-t)(x1,c1) + t(x2,c2), t in [0,1] (all positive), we bisect on H_{s-1}(t) (Hurwitz) in exact
rationals until width < 2^-60, and check a_s(t) and H_1..H_{s-2}(t) have the 'stable' signs at both bracket ends.
Liu's criterion (Liu 1994): a_s>0, H_1..H_{s-2}>0, H_{s-1} changes sign => simple Hopf (transversal) in between,
modulo continuity of the other conditions inside the tiny bracket (not interval-certified: exact computation).
"""
import sys, json, numpy as np, flint
from fractions import Fraction as Fr
import nsite as NS, d1lib as L
Q = flint.fmpq
def rat(a): F = Fr(float(f'{a:.6g}')).limit_denominator(10**9); return Q(F.numerator, F.denominator)
def charpoly(net, x, c):
    n, R, Y, N = net['n'], net['R'], net['Y'], net['N']
    v = [sum(Q(int(R[j, r]))*c[r] for r in range(R.shape[1])) for j in range(R.shape[0])]
    # J_il = sum_j N_ij v_j Y_lj / x_l (k_j x^{y_j} = v_j at the state)
    J = [[sum((Q(int(N[i, j]))*v[j]*int(Y[l, j]) for j in range(len(v)) if N[i, j] and Y[l, j]), Q(0))/x[l]
          for l in range(n)] for i in range(n)]
    cp = flint.fmpq_mat(n, n, [a for r in J for a in r]).charpoly()
    co = [cp[i] for i in range(cp.degree()+1)]; k0 = next(i for i, a in enumerate(co) if a != 0)
    return co[k0:][::-1]     # a0 (=1) ... a_s, highest first
def hurwitz(a):
    s = len(a)-1; out = []
    for m in range(1, s):
        H = [[(a[2*(j+1)-(i+1)] if 0 <= 2*(j+1)-(i+1) <= s else Q(0)) for j in range(m)] for i in range(m)]
        out.append(flint.fmpq_mat(m, m, [e for r in H for e in r]).det())
    return out     # H_1..H_{s-1}
def find_states(net, rng, want):
    while True:
        x, v = L.sample_state(net, rng); ev = NS.eig(net, x, v); nr = int((ev.real > 0).sum())
        if (want == 0 and nr == 0) or (want == 2 and nr == 2 and (np.abs(ev[ev.real > 0].imag) > 0).any()):
            # recover c from the sampler: re-sample with same rng is awkward; solve v = R c by least squares
            c = np.linalg.lstsq(net['R'], v, rcond=None)[0]
            if (c > 0).all(): return x, c
n, rev, seed = int(sys.argv[1]), sys.argv[2] == 'R', int(sys.argv[3])
deads = [tuple(p.split('+')) for p in sys.argv[4:]]
net = NS.nsite(n, rev, deads); rng = np.random.default_rng(seed)
x1, c1 = find_states(net, rng, 0); x2, c2 = find_states(net, rng, 2)
X1 = [rat(a) for a in x1]; C1 = [rat(a) for a in c1]; X2 = [rat(a) for a in x2]; C2 = [rat(a) for a in c2]
def at(t):
    x = [(1-t)*a + t*b for a, b in zip(X1, X2)]; c = [(1-t)*a + t*b for a, b in zip(C1, C2)]
    a = charpoly(net, x, c); return a, hurwitz(a)
a0, h0 = at(Q(0)); a1, h1 = at(Q(1))
print(net['name'], 's =', len(a0)-1, ' t=0: a_s>0', a0[-1] > 0, 'all H>0', all(h > 0 for h in h0), '| t=1: H_{s-1}<0', h1[-1] < 0, 'a_s>0', a1[-1] > 0)
assert a0[-1] > 0 and all(h > 0 for h in h0) and h1[-1] < 0
# find first sign change of H_{s-1} on a grid, then bisect
grid = [Q(i, 64) for i in range(65)]; prev = Q(0)
for t in grid[1:]:
    if at(t)[1][-1] < 0: lo, hi = prev, t; break
    prev = t
for _ in range(60):
    mid = (lo+hi)/2
    if at(mid)[1][-1] > 0: lo = mid
    else: hi = mid
alo, hlo = at(lo); ahi, hhi = at(hi)
ok = alo[-1] > 0 and ahi[-1] > 0 and all(h > 0 for h in hlo[:-1]) and all(h > 0 for h in hhi[:-1]) and hlo[-1] > 0 and hhi[-1] < 0
print('bracket width 2^-60 at t ~', float(lo), ' Liu conditions at both ends:', ok)
# frequency at crossing: omega^2 = a_{s}/a_{s-2}-type; just report float eigenvalues at lo
xs = np.array([float((1-lo)*a+lo*b) for a, b in zip(X1, X2)]); cs = np.array([float((1-lo)*a+lo*b) for a, b in zip(C1, C2)])
ev = NS.eig(net, xs, net['R'] @ cs); ev = ev[np.argsort(-ev.real)][:3]
print('top eigenvalues at bracket:', np.round(ev, 6))
json.dump(dict(net=net['name'], species=net['sp'], reactions=[[list(p.items()), list(q.items())] for p, q in net['rx']],
               rays=net['R'].astype(int).tolist(), x1=[str(a) for a in X1], c1=[str(a) for a in C1], x2=[str(a) for a in X2],
               c2=[str(a) for a in C2], t_lo=str(lo), t_hi=str(hi), liu_ok=ok), open(f'hopf_{net["name"]}_{seed}.json', 'w'), indent=1)
