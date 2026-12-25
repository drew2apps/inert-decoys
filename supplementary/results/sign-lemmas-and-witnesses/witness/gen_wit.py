"""Untrusted generator: full Hopf-witness certificates (study `sign-lemmas-and-witnesses`) from study `decoy-criterion`'s witness_*.json.
 python3 -I gen_wit.py NET X > Wit_NET_X.lean"""
import json, sys, os
from fractions import Fraction as Fr
from math import gcd
from functools import reduce
import flint
Q = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'decoy-criterion')
lcm = lambda L: reduce(lambda a, b: a * b // gcd(a, b), L, 1)

def data(w):
    sp, rx = w['species'], w['reactions']
    ix = {s: i for i, s in enumerate(sp)}
    n, nr = len(sp), len(rx)
    N = [[0] * nr for _ in sp]; Yt = [[0] * n for _ in rx]
    for j, (a, b) in enumerate(rx):
        for s in a.split('+'): N[ix[s]][j] -= 1; Yt[j][ix[s]] += 1
        for s in b.split('+'): N[ix[s]][j] += 1
    x = [Fr(e) for e in w['x']]
    fl = []
    for r, k in enumerate(w['k']):
        f = Fr(k)
        for j, e in enumerate(Yt[r]): f *= x[j] ** e
        fl.append(f)
    L1, L2 = lcm([f.denominator for f in fl]), lcm([e.denominator for e in x])
    FL = [int(f * L1) for f in fl]; XA = [int(e * L2) for e in x]
    om = Fr(w['omega'])
    return sp, N, Yt, FL, L1, XA, L2, om.numerator, om.denominator

def detpoly(M):     # M(t) = t*Dg - B ; returns integer poly coefficients of det
    n = len(M[0]) if False else None

def cert(w):
    sp, N, Yt, FL, L1, XA, L2, wn, wd = data(w)
    n = len(sp)
    A = [[sum(N[i][r] * FL[r] * Yt[r][j] for r in range(len(FL))) for j in range(n)] for i in range(n)]
    def Mt(t, S):
        return flint.fmpz_mat(len(S), len(S), [(t * L1 * XA[i] if i == j else 0) - L2 * A[i][j] for i in S for j in S])
    def interp(S):
        pts = list(range(len(S) + 1))
        vals = [int(Mt(t, S).det()) for t in pts]
        P = flint.fmpq_poly.interpolate if hasattr(flint.fmpq_poly, 'interpolate') else None
        # Lagrange, exact
        co = [Fr(0)] * len(pts)
        for i, ti in enumerate(pts):
            basis = [Fr(1)]; den = Fr(1)
            for j, tj in enumerate(pts):
                if j == i: continue
                basis = [Fr(0)] + basis
                for k in range(len(basis) - 1): basis[k] -= tj * basis[k + 1]
                den *= (ti - tj)
            for k in range(len(basis)): co[k] += vals[i] * basis[k] / den
        assert all(c.denominator == 1 for c in co)
        while len(co) > 1 and co[-1] == 0: co.pop()
        return [int(c) for c in co]
    Qp = interp(list(range(n)))
    c = next(k for k, a in enumerate(Qp) if a != 0)
    # divide by t^c (wd^2 t^2 + wn^2)
    num = [Fr(a) for a in Qp[c:]]; den = [Fr(wn * wn), Fr(0), Fr(wd * wd)]
    q = [Fr(0)] * (len(num) - 2)
    for k in range(len(q) - 1, -1, -1):
        q[k] = num[k + 2] / den[2]
        for j, d in enumerate(den): num[k + j] -= q[k] * d
    assert all(e == 0 for e in num[:2]), 'not divisible'
    s = lcm([e.denominator for e in q]); G = [int(e * s) for e in q]
    g = reduce(gcd, G); G = [e // g for e in G]
    s_num = s // gcd(s, g) if False else None
    # s*Q = t^c (..) G' with G' = G_int ; we had Q = t^c(..) q, q = G*g/s => s*Q = g * t^c (..) G -> keep s/g as rational
    fr = Fr(s, g); assert fr.denominator == 1 or True
    S_ = fr.numerator; extra = fr.denominator   # S_ * Q = extra * t^c(..) G
    G = [e * extra for e in G]
    # conservation laws: integer left nullspace of N
    Nt = flint.fmpz_mat(len(N[0]), n, [N[i][r] for r in range(len(N[0])) for i in range(n)])
    X_, nul = Nt.nullspace()
    Zv = [[int(X_[i, k]) for i in range(n)] for k in range(nul)]
    assert nul == c, (nul, c)
    # choose columns with nonzero minor
    import itertools
    for cols in itertools.combinations(range(n), c):
        if flint.fmpz_mat(c, c, [Zv[k][j] for k in range(c) for j in cols]).det() != 0: break
    X = w['X']; keep = [i for i, s_ in enumerate(sp) if s_ not in (X, 'Z', X + 'Z')]
    R = interp(keep)
    return dict(N=N, Yt=Yt, FL=FL, L1=L1, XA=XA, L2=L2, wn=wn, wd=wd, c=c, s=S_, G=G, Zv=Zv, Zcols=list(cols), keep=keep, R=R)

def lean(name, d):
    L = lambda xs: '[' + ', '.join(str(e) for e in xs) + ']'
    LL = lambda M: '[' + ', '.join(L(r) for r in M) + ']'
    return ('def %s : Cert where\n  N := %s\n  Yt := %s\n  FL := %s\n  L1 := %d\n  XA := %s\n  L2 := %d\n  wn := %d\n  wd := %d\n'
            '  c := %d\n  s := %d\n  G := %s\n  Zv := %s\n  Zcols := %s\n  keep := %s\n  R := %s\n'
            % (name, LL(d['N']), LL(d['Yt']), L(d['FL']), d['L1'], L(d['XA']), d['L2'], d['wn'], d['wd'], d['c'], d['s'],
               L(d['G']), LL(d['Zv']), L(d['Zcols']), L(d['keep']), L(d['R'])))

if __name__ == '__main__':
    net, X = sys.argv[1], sys.argv[2]
    w = json.load(open(os.path.join(Q, 'witness_%s.json' % net)))[X]
    d = cert(w)
    nm = 'w_%s_%s' % (net.replace('_', ''), X)
    out = ['import WitLib', 'set_option maxRecDepth 100000', 'set_option maxHeartbeats 0', 'namespace HWit',
           '/-- %s + (%s + Z <-> %sZ). Species: %s -/' % (net, X, X, ' '.join(w['species'])), lean(nm, d),
           'theorem %s_ok : check %s = true := by decide +kernel' % (nm, nm),
           '/-- sign of `Re(iw r(iw) conj F\'(iw))`; `Re dλ/dα` has the opposite sign (study `decoy-criterion`: %s) -/' % ('+' if Fr(w['transversality']) > 0 else '-'),
           'theorem %s_trans : decide (transNum %s %s 0) = true := by decide +kernel' % (nm, nm, '<' if Fr(w['transversality']) > 0 else '>'),
           'end HWit']
    print('\n'.join(out))
