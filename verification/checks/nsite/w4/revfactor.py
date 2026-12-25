"""Test (and record) the factorisation of the reversible-binding reduced determinant in the flux-ray chart:
   p0_rev = prod_k phi_k (phi_k + lE_k)(phi_k + lF_k) * prod_j h_j * P(x),  P from Theorem A (irreversible),
i.e. every coefficient of (monomial in (phi, lE, lF)) x_T equals c_T. Exact, all T, n = 1..NMAX."""
import sys, os, itertools, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'checks'))
from revclamp import run
from nsite_closed_form import cT
NMAX = int(sys.argv[1]); rep = {}
for n in range(1, NMAX+1):
    t0 = time.time()
    A = run(n, None)
    ref = {frozenset(T): v for T, v in cT(n).items()}
    mons = list(itertools.product([(3, 0, 0), (2, 1, 0), (2, 0, 1), (1, 1, 1)], repeat=n))
    got = {}
    for (mm, T), v in A.items(): got[(mm, frozenset(T))] = v
    mism = sum(1 for mm in mons for T in ref if got.get((mm, T), 0) != ref[T])
    extra = sum(1 for (mm, T) in got if mm not in set(mons) or T not in ref)
    rep[n] = dict(terms=len(A), expected=len(mons)*len(ref), mismatches=mism, extra=extra, seconds=round(time.time()-t0, 1))
    print(n, rep[n], flush=True)
    assert mism == 0 and extra == 0
json.dump(rep, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'revfactor.json'), 'w'), indent=1)
