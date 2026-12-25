# Independent builder for DFC / DFC_R: Jacobian in convex coordinates, char. polynomial by Faddeev-LeVerrier
# over fmpq_mpoly (no sympy charpoly), reduced degree-6 polynomial p, r = p|hX=0, D = dp/dhX.
import flint, sys, time, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))))
from lib import jstore
net = sys.argv[1]; X = sys.argv[2] if len(sys.argv) > 2 else 'ME'
SP = ['M','E','ME','Mp','MpE','Mpp','F','MppF','MpF']
# (reactants, products, flux) ; fluxes on DFC steady states: a = M->Mp cycle flux, b = Mp->Mpp flux
fwd = [ (('M','E'),('ME',),'a','u1'), (('ME',),('Mp','E'),'a',None),
        (('Mp','E'),('MpE',),'b','u2'), (('MpE',),('Mpp','E'),'b',None),
        (('Mpp','F'),('MppF',),'b','u3'), (('MppF',),('Mp','F'),'b',None),
        (('Mp','F'),('MpF',),'a','u4'), (('MpF',),('M','F'),'a',None) ]
HN = ['h'+s for s in SP]
VN = HN + ['a','b'] + (['u1','u2','u3','u4'] if net=='DFC_R' else []) + ['lam']
ctx = flint.fmpq_mpoly_ctx.get(VN, 'lex')
G = dict(zip(VN, ctx.gens()))
rx = []
for re_, pr, fl, u in fwd:
    if net == 'DFC_R' and u:
        rx.append((re_, pr, G[fl] + G[u])); rx.append((pr, re_, G[u]))
    else:
        rx.append((re_, pr, G[fl]))
n = len(SP); Z = ctx.from_dict({})
J = [[Z for _ in range(n)] for _ in range(n)]
for re_, pr, v in rx:
    for s in SP:
        nu = pr.count(s) - re_.count(s)
        if nu == 0: continue
        for s2 in re_:
            J[SP.index(s)][SP.index(s2)] += nu * v * G['h'+s2]
# steady-state check: column sums weighted by conservation laws vanish (M total, E total, F total)
def matmul(A, B):
    return [[sum((A[i][k]*B[k][j] for k in range(n) if not A[i][k].is_zero() and not B[k][j].is_zero()), Z) for j in range(n)] for i in range(n)]
t0 = time.time()
# Faddeev-LeVerrier: char poly det(lam I - J) = sum c_k lam^(n-k), c_0 = 1
M = [[Z]*n for _ in range(n)]; c = [ctx.from_dict({(0,)*len(VN): 1})]
I = [[c[0] if i == j else Z for j in range(n)] for i in range(n)]
for k in range(1, n+1):
    M = [[M[i][j] + (c[-1] if i == j else Z) for j in range(n)] for i in range(n)]   # M_k = J M_{k-1} + c_{k-1} I
    JM = matmul(J, M)
    ck = -sum((JM[i][i] for i in range(n)), Z) / k
    c.append(ck); M = JM
print(net, 'charpoly in', round(time.time()-t0, 1), 's', file=sys.stderr)
assert all(x.is_zero() for x in c[7:]), 'lambda^3 factor'
p = c[:7]
iX = VN.index('h'+X)
def todict(P):
    out = {}
    for m, k in P.to_dict().items():
        assert k.denominator == 1
        out[tuple(m)] = int(k.numerator)
    return out
pd = [todict(P) for P in p]
r = [{m: k for m, k in P.items() if m[iX] == 0} for P in pd]
D = [{tuple(e - (1 if i == iX else 0) for i, e in enumerate(m)): k for m, k in P.items() if m[iX] == 1} for P in pd]
assert all(m[iX] <= 1 for P in pd for m in P), 'affine in hX'
names = [v for v in VN if v != 'lam']
assert all(m[VN.index('lam')] == 0 for P in pd for m in P)
def strip(P): return {tuple(m[i] for i in range(len(VN)) if VN[i] != 'lam'): k for m, k in P.items()}
jstore.dump({'names': names, 'p': [strip(P) for P in pd], 'r': [strip(P) for P in r], 'D': [strip(P) for P in D]}, f'my_{net}_{X}.json')
print(net, X, 'terms p', [len(P) for P in pd], 'r', [len(P) for P in r], 'D', [len(P) for P in D])
