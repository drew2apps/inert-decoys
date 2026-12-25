"""First Lyapunov coefficient (Kuznetsov 1998, eq. 3.20; f quadratic so C = 0) of the extended system at a design
point, in coordinates on the stoichiometric subspace. Usage: python3 lyap.py X key"""
import sys, json, numpy as np; sys.path.insert(0, '.'); import rdlib as L
from scipy.linalg import orth, eig
X, key = sys.argv[1], sys.argv[2]
r = json.load(open('frontier.json'))[X][key]
x = L.ss(*r['free']); kon = r['kon_per_M_s'] / 1e9; koff = r['koff']; xX = x[L.IX[X]]
z = r['alpha'] / kon; XZ = kon * xX * z / koff
sp, Nm, Ym, k = L.ext_network(X, kon, koff); xe = np.concatenate([x, [z, XZ]])
V = orth(Nm); A = V.T @ L.jac(xe, Nm, Ym, k) @ V
def B(u, v):  # u, v reduced (complex)
    U, W_ = V @ u, V @ v; out = np.zeros(len(xe), complex)
    for j in range(len(k)):
        rs = np.where(Ym[j] > 0)[0]
        if len(rs) == 2:
            a, b = rs; out += Nm[:, j] * k[j] * (U[a] * W_[b] + U[b] * W_[a])
        elif len(rs) == 1 and Ym[j, rs[0]] == 2:
            a = rs[0]; out += Nm[:, j] * k[j] * 2 * U[a] * W_[a]
    return V.T @ out
ev, vl, vr = eig(A, left=True)
i = np.argmin(np.abs(ev - 1j * r['w'])); w = ev[i].imag
q = vr[:, i]; p = vl[:, i]; p = p / np.conj(np.vdot(p, q))  # <p, q> = p^H q = 1
assert abs(np.vdot(p, q) - 1) < 1e-9
n = A.shape[0]
h11 = np.linalg.solve(A, B(q, np.conj(q)))
h20 = np.linalg.solve(2j * w * np.eye(n) - A, B(q, q))
l1 = (1 / (2 * w)) * np.real(np.vdot(p, -2 * B(q, h11) + B(np.conj(q), h20)))
print(X, key, 'eigenvalue', ev[i], 'l1 =', l1, '(scale-dependent; sign decides: <0 supercritical)')
json.dump(dict(X=X, key=key, w=float(w), l1=float(l1), Re_lambda=float(ev[i].real)), open(f'lyap_{X}_{key}.json', 'w'))
