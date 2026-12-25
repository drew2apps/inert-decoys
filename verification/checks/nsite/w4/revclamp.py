"""R5(a), reversible binding: is r0 for X in {M_{n-1}E, M_1F} coefficientwise positive in the flux-ray chart?
Network: per site k, bE: M_k+E->C_k, uE: C_k->M_k+E, cE: C_k->M_{k+1}+E, bF: M_{k+1}+F->D_{k+1},
uF: D_{k+1}->M_{k+1}+F, cF: D_{k+1}->M_k+F.  Steady-state fluxes (flux-ray chart): bE = phi+lE, uE = lE, cE = phi,
bF = phi+lF, uF = lF, cF = phi; every (x, phi, lE, lF) > 0 is a steady state (rate constants v/x^y).
r0 = (-1)^s sum_{|S|=s, X not in S} det J[S,S], J = N diag(v) Y^T diag(h):  coefficient of prod_{j in S} h_j is
(-1)^s sum_{|R|=s} v_R det N[S,R] det Y[S,R]. A reaction set with a nonzero term takes exactly 3 reactions per site
with distinct source complexes and independent columns (6 options per site); for each option tuple the minors are
computed by Plucker duality from the 3 conservation laws W and the left kernel Z_R of Y_R (det N[S,R] det Y[S,R] =
kappa_R det W[:,T] det Z_R[T,:], kappa_R fixed from one direct minor and checked on a second).
Usage: python3 -I revclamp.py n [check]"""
import sys, os, itertools, json, random, time
from fractions import Fraction as Fr
import flint
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'checks'))
from nsite_closed_form import species

def site_rx(k):
    M0, M1, C, D = f'M{k}', f'M{k+1}', f'M{k}E', f'M{k+1}F'
    return {'bE': ({M0: 1, 'E': 1}, {C: 1}), 'uE': ({C: 1}, {M0: 1, 'E': 1}), 'cE': ({C: 1}, {M1: 1, 'E': 1}),
            'bF': ({M1: 1, 'F': 1}, {D: 1}), 'uF': ({D: 1}, {M1: 1, 'F': 1}), 'cF': ({D: 1}, {M0: 1, 'F': 1})}

# weights as dicts monomial (deg_phi, deg_lE, deg_lF) -> coeff ; per reaction linear forms
LIN = {'bE': {(1, 0, 0): 1, (0, 1, 0): 1}, 'uE': {(0, 1, 0): 1}, 'cE': {(1, 0, 0): 1},
       'bF': {(1, 0, 0): 1, (0, 0, 1): 1}, 'uF': {(0, 0, 1): 1}, 'cF': {(1, 0, 0): 1}}
OPTIONS = [('uE', 'bF', 'cF'), ('cE', 'bF', 'cF'), ('bE', 'bF', 'cF'), ('bE', 'cE', 'uF'), ('bE', 'cE', 'cF'), ('bE', 'cE', 'bF')]

def pmul(a, b):
    out = {}
    for m1, c1 in a.items():
        for m2, c2 in b.items():
            m = tuple(x+y for x, y in zip(m1, m2)); out[m] = out.get(m, 0) + c1*c2
    return {m: c for m, c in out.items() if c}

OPTW = []
for o in OPTIONS:
    w = {(0, 0, 0): 1}
    for r in o: w = pmul(w, LIN[r])
    OPTW.append(w)

def det3(a, b, c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1]) - a[1]*(b[0]*c[2]-b[2]*c[0]) + a[2]*(b[0]*c[1]-b[1]*c[0]))

def lawvec(s):
    if s in ('E',): return (0, 1, 0)
    if s in ('F',): return (0, 0, 1)
    if s.endswith('E'): return (1, 1, 0)
    if s.endswith('F'): return (1, 0, 1)
    return (1, 0, 0)

def run(n, X):
    sp = species(n); ix = {s: i for i, s in enumerate(sp)}; m = len(sp); s_ = 3*n
    W = {t: lawvec(t) for t in sp}
    Ts = [T for T in itertools.combinations(sp, 3) if X is None or X in T]
    Tw = {T: det3(*[W[t] for t in T]) for T in Ts}
    Ts = [T for T in Ts if Tw[T]]
    acc = {}   # (monomial tuple over sites, T) -> int
    site = [site_rx(k) for k in range(n)]
    for tup in itertools.product(range(6), repeat=n):
        rx = [site[k][r] for k in range(n) for r in OPTIONS[tup[k]]]
        Nm = [[0]*s_ for _ in range(m)]; Ym = [[0]*s_ for _ in range(m)]
        for j, (a, b) in enumerate(rx):
            for t, c in a.items(): Nm[ix[t]][j] -= c; Ym[ix[t]][j] += c
            for t, c in b.items(): Nm[ix[t]][j] += c
        Yf = flint.fmpz_mat(m, s_, [x for row in Ym for x in row])
        # left kernel of Y_R: nullspace of Y^T (m columns)
        YT = Yf.transpose(); ns, r = YT.nullspace()
        if r != m - s_: continue       # Y_R rank-deficient: det Y[S,R] = 0 for all S
        Z = [[ns[i, j] for j in range(r)] for i in range(m)]
        zc = {T: det3(*[Z[ix[t]] for t in T]) for T in Ts}
        nz = [T for T in Ts if zc[T] != 0]
        if not nz: continue
        # kappa from one direct minor
        def direct(T):
            S = [i for i in range(m) if sp[i] not in T]
            dn = flint.fmpz_mat([[Nm[i][j] for j in range(s_)] for i in S]).det()
            dy = flint.fmpz_mat([[Ym[i][j] for j in range(s_)] for i in S]).det()
            return int(dn)*int(dy)
        T0 = nz[0]; kap = flint.fmpq(direct(T0))/(Tw[T0]*zc[T0])
        if len(nz) > 1:
            T1 = nz[-1]; assert direct(T1) == kap*Tw[T1]*zc[T1]
        wt = {(): 1}
        for k in range(n):
            wt = {mm + (mk,): c*ck for mm, c in wt.items() for mk, ck in OPTW[tup[k]].items()}
        sign = (-1)**s_
        for T in nz:
            v = sign*kap*Tw[T]*zc[T]
            assert v.q == 1
            v = int(v.p)
            for mm, c in wt.items():
                key = (mm, T); acc[key] = acc.get(key, 0) + c*v
    return {k: v for k, v in acc.items() if v}

if __name__ == '__main__':
    n = int(sys.argv[1]); rep = {}
    for X in (f'M{n-1}E', 'M1F', 'M0E'):
        t0 = time.time(); A = run(n, X)
        neg = [(k, v) for k, v in A.items() if v < 0]
        irr = {k[1]: v for k, v in A.items() if all(mk == (3, 0, 0) for mk in k[0])}
        rep[X] = dict(terms=len(A), negative=len(neg), example_negative=[(str(k), v) for k, v in neg[:3]],
                      irreversible_face_terms=len(irr), seconds=round(time.time()-t0, 1))
        print(n, X, rep[X], flush=True)
        json.dump(rep, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), f'revclamp_n{n}.json'), 'w'), indent=1)
