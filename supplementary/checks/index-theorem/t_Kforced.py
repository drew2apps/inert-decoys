"""check `index-theorem`: one-law saddles where Theorem N forces firing although p0 r0 > 0 for that X (nR(r) - nR(p) = +2), and the
sign pattern of the kernel vector k on supp(l). Tests study `index-theorem`'s 'forced route exists iff k not sign-definite'."""
import sys, os, json, random, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ['X'] = '1'
from fractions import Fraction as Fr
import sympy as sp
sys.argv = ['t_N.py', sys.argv[1], '0', '0']
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 't_N.py')).read().split('stats = dict(')[0]
exec(src.replace('rng.choice([3, 3, 4, 4, 5])', 'rng.choice([4, 5, 5, 6])'))
found = []; t0 = time.time(); nets = 0
while time.time() - t0 < float(os.environ.get('TBUDGET', '240')) and len(found) < 3:
    g = gen_net()
    if g is None: continue
    S, rx = g; N, Y = mats(S, rx)
    if sp.Matrix(N).rank() != len(S) - 1: continue
    try: draw = interior_flux(N)
    except Exception: draw = None
    if draw is None: continue
    nets += 1
    l = sp.Matrix(N).T.nullspace()[0]
    for _ in range(20):
        v = draw()
        if v is None: break
        x = randx(len(S)); J = jac(N, Y, v, x); cl, P = strip(charpoly(J))
        if cl != 1 or P[0] >= 0 or has_imag_root(P): continue
        nP = n_rhp(P)
        if nP != 1: continue
        k = sp.Matrix(J).nullspace()[0]
        for i, X in enumerate(S):
            if l[i] == 0: continue
            R = charpoly(minor(J, i))
            if R[0] == 0 or has_imag_root(R): continue
            nR = n_rhp(R)
            if nR - nP not in (0, 1) and P[0] * R[0] > 0:
                f, w = decide(P, R)
                sg = sorted(set(int(sp.sign(k[j] * (1 if l[j] > 0 else -1))) for j in range(len(S)) if l[j] != 0))
                anyneg = any(P[0] * charpoly(minor(J, j))[0] < 0 for j in range(len(S)) if l[j] != 0)
                found.append(dict(S=S, rx=rx, l=[str(e) for e in l], x=[str(e) for e in x], v=[str(e) for e in v], X=X, nR=nR,
                                  fires=f, k=[str(e) for e in k], k_sign_on_supp=sg, some_X_with_p0r0_neg=anyneg))
                print(found[-1], flush=True); break
print('nets', nets, 'found', len(found), 'secs', round(time.time() - t0))
json.dump(found, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'Kforced.json'), 'w'), indent=1)
