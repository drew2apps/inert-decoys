"""check `sign-lemmas-and-witnesses` H5: published Markevich (BIOMD0000000026): falsification sampling of study `sign-lemmas-and-witnesses`'s 'r0 > 0 at every positive steady
state' (X = M_MKP3, Mp_MAPKK, Mp_MKP3) and of 'W > 0 at every saddle'. States from free (M, MAPKK, MKP3) by study `sign-lemmas-and-witnesses`'s
parametrisation, each re-verified exactly (N v = 0) with check `sign-lemmas-and-witnesses`'s parser and Jacobian."""
import sys, os, random, math
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_bt import charpoly
from check_beyond import load, jac, minor, nz, fluxes
S, N, Y, k = load('BIOMD0000000026')
k1, k_1, k2, k3, k_3, k4, h1, h_1, h2, h3, h_3, h4, h_4, h5, h6, h_6 = k
def ss(M, E, F):
    ME = k1 * M * E / (k_1 + k2); MpF = k2 * ME / h5; Mp = MpF * (h_4 + h5) / (h4 * F)
    MpE = k3 * Mp * E / (k_3 + k4); MppF = k4 * MpE / h2; Mpp = MppF * (h_1 + h2) / (h1 * F)
    Xd = (h2 * MppF + h_3 * Mp * F) / h3; MF = (h5 * MpF + h_6 * M * F) / h6
    v = dict(M=M, Mp=Mp, Mpp=Mpp, MAPKK=E, MKP3=F, M_MAPKK=ME, Mp_MAPKK=MpE, Mpp_MKP3=MppF, Mp_MKP3_dep=Xd, Mp_MKP3=MpF, M_MKP3=MF)
    return [v[s] for s in S]
random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 3); n = int(sys.argv[2]) if len(sys.argv) > 2 else 1500
Xs = ['M_MKP3', 'Mp_MAPKK', 'Mp_MKP3']; r0neg = {X: 0 for X in Xs}; sad = 0; wneg = {X: 0 for X in Xs}
rnd = lambda: Fr(2) ** random.randint(-14, 18) * Fr(random.randint(1, 15), random.randint(1, 15))
for _ in range(n):
    x = ss(rnd(), rnd(), rnd()); v = fluxes(N, Y, k, x)
    assert all(sum(N[a][b] * v[b] for b in range(len(v))) == 0 for a in range(len(S)))
    J = jac(N, Y, v, x); p = charpoly(J); cz = nz(p); pr = p[cz:]; issad = pr[0] < 0; sad += issad
    for X in Xs:
        r = charpoly(minor(J, S.index(X))); rz = nz(r); assert rz == cz - 1; rr = r[rz:]
        r0neg[X] += rr[0] <= 0
        if issad: wneg[X] += pr[1] * rr[0] - pr[0] * rr[1] <= 0
print('states', n, 'saddles', sad, '| r0 <= 0 counts:', r0neg, '| W <= 0 at saddles:', wneg)
