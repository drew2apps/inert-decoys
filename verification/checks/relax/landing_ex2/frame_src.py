import numpy as np
from flint import arb, arb_mat
from scipy.linalg import solve_continuous_lyapunov
import fastsys
def conc(q, F):          # second example: chart (q, F) = ([Mp], [F]); E from the kinase law E + ME + MpE = 8
    E = (8 - 16*q*F)/(1 + 4*q)
    return dict(Mp=q, Mpp=2*q*E/F, ME=16*q*F, MpE=4*q*E, MppF=8*q*E, MpF=4*q*F, F=F, E=E)
def uf(q, F):            # u = 15 - (F + MppF + MpF): the decoy lowers the phosphatase (and substrate) total
    E = (8 - 16*q*F)/(1 + 4*q); return 15 - F - 8*q*E - 4*q*F
def det(M):
    n = len(M)
    if n == 1: return M[0][0]
    s = arb(0)
    for j in range(n):
        s += (-1)**j*M[0][j]*det([r[:j] + r[j+1:] for r in M[1:]])
    return s
K8 = fastsys.K
G = {'M': [-1]*6, 'E': [0,0,-1,-1,0,0], 'F': [0,0,0,0,-1,-1], 'Mp': [1,0,0,0,0,0], 'Mpp': [0,1,0,0,0,0]}
FLUX = [(K8[0], 'M', 'E', [0,0,1,0,0,0]), (K8[2], 'Mp', 'E', [-1,0,0,1,0,0]), (K8[4], 'Mpp', 'F', [0,-1,0,0,1,0]), (K8[6], 'Mp', 'F', [-1,0,0,0,0,1])]
def col(v): return arb_mat([[arb(t) if not isinstance(t, arb) else t] for t in v])
def dot(a, b): return sum((arb(x)*y for x, y in zip(a, b)), arb(0))
def Qf(x, y):
    out = [arb(0)]*6
    for kk, a_, b_, st in FLUX:
        c = arb(kk)/2*(dot(G[a_], x)*dot(G[b_], y) + dot(G[a_], y)*dot(G[b_], x))
        out = [o + c*t for o, t in zip(out, st)]
    return out
def posdef(M, n):
    return all(arb_mat([[M[i, j] for j in range(k)] for i in range(k)]).det() > 0 for k in range(1, n + 1))
def build(fd):
    q, F_ = arb(fd['q']), arb(fd['F']); c = conc(q, F_); u = uf(q, F_)
    y = [c[s] for s in ['Mp', 'Mpp', 'ME', 'MpE', 'MppF', 'MpF']]
    lab = 'A (u=%s)' % u.str(8) if u > 8 else 'B (u=%s)' % u.str(8)
    J = fastsys.jac(y, u)
    Adj = [[(-1)**(i + j)*det([[J[r][cc] for cc in range(6) if cc != i] for r in range(6) if r != j]) for j in range(6)] for i in range(6)]
    jc = max(range(6), key=lambda j: max(abs(float(Adj[i][j].mid())) for i in range(6)))
    ir = max(range(6), key=lambda i: max(abs(float(Adj[i][j].mid())) for j in range(6)))
    v = [Adj[i][jc] for i in range(6)]; w = Adj[ir]
    vnorm = arb(float(np.linalg.norm([float(t.mid()) for t in v])))
    v = [t/vnorm for t in v]
    wv = sum((x*y for x, y in zip(w, v)), arb(0)); w = [t/wv for t in w]                    # w*.v* = 1, |v*|~1
    Jm = np.array([[float(t.mid()) for t in r] for r in J])
    # B0: float basis of ker(w_mid)
    wm = np.array([float(t.mid()) for t in w]); _, _, Vt = np.linalg.svd(wm[None, :]); B0 = Vt[1:].T
    Pi = arb_mat([[(arb(1) if i == j else arb(0)) - v[i]*w[j] for j in range(6)] for i in range(6)])
    Bs = Pi*arb_mat([[arb(float(B0[i, j])) for j in range(5)] for i in range(6)])
    Mfull = arb_mat([[v[i]] + [Bs[i, j] for j in range(5)] for i in range(6)])
    Minv = Mfull.inv()
    L = arb_mat([[Minv[i, j] for j in range(6)] for i in range(1, 6)])
    Ja = arb_mat(J)
    A = L*Ja*Bs
    Am = np.array([[float(A[i, j].mid()) for j in range(5)] for i in range(5)])
    P5n = solve_continuous_lyapunov(Am.T, -np.eye(5)); P5n = (P5n + P5n.T)/2
    P5 = arb_mat([[arb(float(P5n[i, j])) for j in range(5)] for i in range(5)])

    return dict(e=y, u=u, v=v, w=w, B=Bs, L=L, A=A, P5n=P5n)
