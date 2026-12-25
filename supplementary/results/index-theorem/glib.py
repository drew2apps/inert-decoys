"""earlier study `index-theorem` helpers: general network, exact decoy decision at any frequency (check `stable-core-firing` method), Theorem D route flags.
Polynomials: charpoly/strip from checklib are HIGH->LOW; AB/samples from check_decide."""
import sys, os, random
from fractions import Fraction as Fr
H = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(H, '..', '..')
sys.path.insert(0, os.path.join(ROOT, 'checks/stable-core-firing'))
sys.path.insert(0, os.path.join(ROOT, 'results/sign-lemmas-and-witnesses/beyond'))
sys.path.insert(0, os.path.join(ROOT, 'results/decoy-criterion'))
import checklib as L
from check_decide import AB, samples
import thmD

def network(name):
    if name.startswith('nsite'): return thmD.nsite(int(name[5:]))
    if name in ('NINE', 'NINE_R', 'ONE', 'ONE_R'):
        sp, rx = L.NETS[name]
        return list(sp), [tuple(r.split('>')) for r in rx]
    return thmD.from_extraction(name)

def tz(p):  # trailing zeros of HIGH->LOW poly
    k = 0
    while k < len(p) and p[len(p) - 1 - k] == 0: k += 1
    return k

def analyse(S, N, Y, x, v):
    """returns dict with P (reduced, HIGH->LOW), saddle flag, and per-species: inlaw, r0, W, fires (any w), w."""
    J = L.jac(N, Y, v, x); n = len(S)
    Pf = L.charpoly(J); cl = tz(Pf); P = L.strip(Pf, cl)
    p0, p1 = P[-1], P[-2]
    out = dict(cl=cl, p0=p0, saddle=p0 < 0, stable=L.routh_stable(P), per={})
    for i, X in enumerate(S):
        Rf = L.charpoly(L.minor(J, i))
        if cl == 0 or tz(Rf) != cl - 1: continue
        R = L.strip(Rf, cl - 1); r0, r1 = R[-1], R[-2]
        W = p1 * r0 - p0 * r1
        A, Bp = AB(P, R); F = L.pmul(A, Bp); hit = None
        if F:
            for t in samples(F):
                if L.peval(Bp, t) > 0 and L.peval(A, t) < 0: hit = t; break
        out['per'][X] = dict(r0=r0, W=W, thmD=(p0 * r0 < 0 and W > 0), fires=hit is not None, w=hit)
    return out

def randx(S, rng, span=3):
    return [Fr(2) ** rng.randint(-span, span) * Fr(rng.randint(1, 9), rng.randint(1, 9)) for _ in S]
