"""check `index-theorem`: exact witness against study `index-theorem`'s Lemma K reading 'at a saddle, some X is forced iff k is not sign-definite'.
One-law network, saddle with nR(p) = 1, kernel vector k > 0, yet X = earlier has nR(r) = 3 (Theorem N forces firing),
and the decoy pair is realised from reactions."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import sympy as sp
from checklib import *
c = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'Kforced.json')))[1]
S = c['S']; rx = [tuple(r) for r in c['rx']]; N, Y = mats(S, rx)
x = [Fr(e) for e in c['x']]; v = [Fr(e) for e in c['v']]
assert all(sum(N[a][b] * v[b] for b in range(len(rx))) == 0 for a in range(len(S)))
print('rank N', sp.Matrix(N).rank(), 'law', list(sp.Matrix(N).T.nullspace()[0]))
J = jac(N, Y, v, x); cl, P = strip(charpoly(J)); print('zero roots', cl, 'p0', P[0], 'nR(p)', n_rhp(P))
k = sp.Matrix(J).nullspace()[0]; print('ker J', list(k))
for i, X in enumerate(S):
    z, R = strip(charpoly(minor(J, i))); f, w = decide(P, R)
    row = dict(nR=n_rhp(R), p0r0_neg=P[0] * R[0] < 0, fires=f)
    if f:
        e = extended_check(S, N, Y, x, v, X, w, P, R); row.update(w=str(w), q1=e['q1'], div=e['div'], rest_nR=e['rest_nR'], re_dl=float(e['re_dl']))
    print(X, row)
kk = [v[j] / sp.prod([x[s] ** Y[s][j] for s in range(len(S))]) for j in range(len(rx))]
print('rate constants', [str(e) for e in kk])
