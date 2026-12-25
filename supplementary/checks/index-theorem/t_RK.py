"""check `index-theorem`: Lemma R on NINE / NINE_R (nR(p) = [p0 < 0] at random positive steady states, exact) and Theorem G's
conclusion (saddle & r0 > 0 => fires, W > 0); Lemma K on random one-law networks (exact identity)."""
import sys, os, json, random, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import sympy as sp
from checklib import *
rng = random.Random(27)
SP9 = ['M', 'Mp', 'Mpp', 'E', 'F', 'ME', 'MpE', 'MppF', 'MpF']
RX9 = [('M+E', 'ME'), ('ME', 'Mp+E'), ('Mp+E', 'MpE'), ('MpE', 'Mpp+E'), ('Mpp+F', 'MppF'), ('MppF', 'Mp+F'), ('Mp+F', 'MpF'), ('MpF', 'M+F')]
RX9R = RX9 + [('ME', 'M+E'), ('MpE', 'Mp+E'), ('MppF', 'Mpp+F'), ('MpF', 'Mp+F')]
def rx_flux(rxl, a, b, rev):
    v = {('M+E', 'ME'): a, ('ME', 'Mp+E'): a, ('Mp+F', 'MpF'): a, ('MpF', 'M+F'): a,
         ('Mp+E', 'MpE'): b, ('MpE', 'Mpp+E'): b, ('Mpp+F', 'MppF'): b, ('MppF', 'Mp+F'): b}
    out = []
    for r in rxl:
        if r in v: out.append(v[r])
        else: out.append(None)
    # reversible pairs: add back-flux to forward binding
    for idx, r in enumerate(rxl):
        if out[idx] is None:
            back = rev[r]; fwd = rxl.index((r[1], r[0])); out[idx] = back; out[fwd] += back
    return out
res = {}
for name, rxl in (() if os.environ.get('ONLYK') else (('NINE', RX9), ('NINE_R', RX9R))):
    N, Y = mats(SP9, rxl); st = dict(states=0, saddles=0, lemmaR_viol=0, nR_hist={}, G_pairs=0, G_fire=0, G_Wpos=0, G_viol=0)
    while st['states'] < 400:
        x = [Fr(2) ** rng.randint(-5, 5) * Fr(rng.randint(1, 9), rng.randint(1, 9)) for _ in SP9]
        a, b = Fr(rng.randint(1, 9), rng.randint(1, 9)), Fr(rng.randint(1, 9), rng.randint(1, 9)) * Fr(2) ** rng.randint(-4, 4)
        rev = {r: Fr(rng.randint(1, 9), rng.randint(1, 9)) * Fr(2) ** rng.randint(-4, 4) for r in rxl if r not in RX9}
        v = rx_flux(rxl, a, b, rev)
        assert all(sum(N[i][j] * v[j] for j in range(len(v))) == 0 for i in range(9))
        J = jac(N, Y, v, x); cl, P = strip(charpoly(J))
        if cl != 3: continue
        st['states'] += 1; assert not has_imag_root(P)
        nP = n_rhp(P); key = 'p0<0=%d nR=%d' % (P[0] < 0, nP); st['nR_hist'][key] = st['nR_hist'].get(key, 0) + 1
        if nP != int(P[0] < 0): st['lemmaR_viol'] += 1
        if P[0] < 0:
            st['saddles'] += 1
            for i, X in enumerate(SP9):
                z, R = strip(charpoly(minor(J, i)))
                if z != 2 or R[0] <= 0: continue
                st['G_pairs'] += 1
                f, _ = decide(P, R); W = P[1] * R[0] - P[0] * R[1]
                st['G_fire'] += int(bool(f)); st['G_Wpos'] += int(W > 0); st['G_viol'] += int(not f or W <= 0)
    res[name] = st; print(name, st, flush=True)
# Lemma K: random one-law networks
st = dict(states=0, ident_ok=0, adj_ok=0)
while st['states'] < 300:
    n = rng.choice([3, 4, 5]); S = ['S%d' % i for i in range(n)]
    cx = [(i,) for i in range(n)] + [tuple(sorted(c)) for c in itertools.combinations_with_replacement(range(n), 2)]
    wt = [rng.choice([1, 2]) for _ in S]
    pairs = [(p, q) for p in cx for q in cx if p != q and sum(wt[i] for i in p) == sum(wt[i] for i in q)]
    rx = [('+'.join(S[i] for i in p), '+'.join(S[i] for i in q)) for p, q in rng.sample(pairs, min(len(pairs), rng.randint(4, 9)))]
    N, Y = mats(S, rx)
    if sp.Matrix(N).rank() != n - 1: continue
    K = sp.Matrix(N).nullspace()
    if not K: continue
    # random positive flux: positive integer combination if possible
    found = None
    for _ in range(200):
        cf = [rng.randint(-3, 6) for _ in K]
        vv = sum((cf[t] * K[t] for t in range(len(K))), sp.zeros(len(rx), 1))
        if all(e > 0 for e in vv): found = [Fr(int(sp.fraction(e)[0]), int(sp.fraction(e)[1])) for e in vv]; break
    if not found: continue
    x = [Fr(rng.randint(1, 9), rng.randint(1, 9)) for _ in S]
    J = jac(N, Y, found, x); cl, P = strip(charpoly(J))
    if cl != 1: continue
    st['states'] += 1
    l = sp.Matrix(N).T.nullspace()[0]; Jm = sp.Matrix(J); k = Jm.nullspace()[0]
    adj = Jm.adjugate(); kap = None
    lk = (l.T * k)[0]
    ok = True
    for i, X in enumerate(S):
        Rf = charpoly(minor(J, i)); R0 = Rf[0]
        lhs = sp.Rational(R0.numerator, R0.denominator) / sp.Rational(P[0].numerator, P[0].denominator)
        ok &= sp.simplify(lhs - l[i] * k[i] / lk) == 0
    # adj(J) = kappa k l^T
    M = k * l.T; ii = next(t for t in range(n * n) if M[t] != 0); kap = adj[ii] / M[ii]
    st['adj_ok'] += int(sp.simplify(adj - kap * M) == sp.zeros(n, n)); st['ident_ok'] += int(ok)
res['lemmaK'] = st; print('Lemma K', st)
json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'RK.json'), 'w'), indent=1)
