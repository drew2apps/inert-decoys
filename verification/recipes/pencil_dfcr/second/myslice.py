# Independent computation of slices of the region-substituted Delta5 of Q_t = r + t*lam*D (DFC_R or DFC, X = ME).
# Independent of pencil_sliced.py: own builder (mybuild.py), own Hurwitz expansion (Leibniz over permutations),
# own substitution (monomial-wise, outer variables t, a, b kept as dict keys), own truncated products.
import sys, itertools, random, time, resource, json, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))))
from lib import jstore
import flint
net = sys.argv[1]
my = jstore.load(f'my_{net}_ME.json'); N = my['names']
INNER = ['hM','hMp','hE','hF','hMpE','hMpF'] + (['u1','u2','u3','u4'] if net == 'DFC_R' else []) + ['tau','z']
ci = flint.fmpz_mpoly_ctx.get(INNER, 'lex'); IG = dict(zip(INNER, ci.gens()))
hM,hMp,hE,hF,tau,z = [IG[x] for x in ('hM','hMp','hE','hF','tau','z')]
g = hE + hM
A = hE*hM + tau                                  # g*hMpp
gK = hE*hF*hM*hMp*g + A*(hE*hF*hM + hE*hF*hMp + hE*hM*hMp + hF*hM*hMp)
Bf = gK + z                                      # (g*hMp*tau)*hMppF
C = g*hMp*tau
FAC = {(0,0): g*C, (1,0): A*C, (0,1): g*Bf, (1,1): A*Bf}   # gC * hMpp^e1 hMppF^e2 after substitution
ia, ib, i1, i2 = N.index('a'), N.index('b'), N.index('hMpp'), N.index('hMppF')
imap = [(N.index(v), k) for k, v in enumerate(INNER) if v in N]
def subst(P, tdeg):
    # P: dict monomial(N) -> int ; returns dict (t,a,b) -> fmpz_mpoly(INNER) of gC * P(A/g, Bf/C)
    groups = {}
    for m, c in P.items():
        assert m[i1] <= 1 and m[i2] <= 1
        e = [0]*len(INNER)
        for jN, k in imap: e[k] = m[jN]
        key = (tdeg, m[ia], m[ib], m[i1], m[i2])
        groups.setdefault(key, {})[tuple(e)] = c
    out = {}
    for (td, ea, eb, e1, e2), d in groups.items():
        pol = ci.from_dict(d) * FAC[(e1, e2)]
        k = (td, ea, eb)
        out[k] = out[k] + pol if k in out else pol
    return out
r, D = my['r'], my['D']
q = []
for i in range(7):
    qi = subst(r[i], 0)
    if i < 6:
        for k, v in subst(D[i+1], 1).items(): qi[k] = qi[k] + v if k in qi else v
    q.append({k: v for k, v in qi.items() if not v.is_zero()})
# Leibniz expansion of the 5x5 Hurwitz determinant, H[i][j] = q_{2j-i} (1-based), 0 outside 0..6
def sgn(p):
    s = 1; p = list(p)
    for i in range(len(p)):
        for j in range(i+1, len(p)):
            if p[i] > p[j]: s = -s
    return s
EXP5 = {}
for perm in itertools.permutations(range(5)):
    idx = [2*(perm[i]+1) - (i+1) for i in range(5)]
    if any(x < 0 or x > 6 for x in idx): continue
    key = tuple(sorted(idx)); EXP5[key] = EXP5.get(key, 0) + sgn(perm)
EXP5 = {k: v for k, v in EXP5.items() if v}
def addk(x, y): return tuple(a+b for a, b in zip(x, y))
def le(x, y): return all(a <= b for a, b in zip(x, y))
def slice_poly(T):
    S = None
    for facs, c in EXP5.items():
        facs = sorted(facs, key=lambda i: len(q[i]))
        part = {(0,0,0): None}            # None = 1
        for n_, i in enumerate(facs):
            last = n_ == len(facs) - 1; new = {}
            rest = facs[n_+1:]
            lo = tuple(sum(min(k[c] for k in q[j]) for j in rest) for c in range(3))
            hi = tuple(sum(max(k[c] for k in q[j]) for j in rest) for c in range(3))
            for k1, P1 in part.items():
                for k2, P2 in q[i].items():
                    k = addk(k1, k2)
                    # keep k only if T - k lies in the box [lo, hi] reachable by the remaining factors
                    if not all(lo[c] <= T[c] - k[c] <= hi[c] for c in range(3)): continue
                    pr = P2 if P1 is None else P1 * P2
                    new[k] = new[k] + pr if k in new else pr
            part = new
            if not part: break
        if T in part and part[T] is not None:
            S = part[T]*c if S is None else S + part[T]*c
    return S
if __name__ == '__main__':
    # their random points (seed and variable order of pencil_sliced.py: W = rest + tau, z, t)
    Wt = ['hM','hMp','hE','hF','hMpE','hMpF','a','b'] + (['u1','u2','u3','u4'] if net == 'DFC_R' else []) + ['tau','z','t']
    random.seed(20261219); PTS = [{w: random.randint(1, 9) for w in Wt} for _ in range(3)]
    for arg in sys.argv[2:]:
        T = tuple(int(x) for x in arg.split(','))
        t0 = time.time(); S = slice_poly(T)
        if S is None: print('slice', T, 'ZERO'); continue
        neg = sum(1 for c in S.coeffs() if c < 0)
        vals = []
        for pt in PTS:
            v = int(S(*[pt[w] for w in INNER])) * pt['t']**T[0] * pt['a']**T[1] * pt['b']**T[2]
            vals.append(v)
        print(f'slice {T}: terms {len(S)} negative {neg} vals {vals} ({time.time()-t0:.1f} s, maxrss {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20:.2f} GB)', flush=True)
