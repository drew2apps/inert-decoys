"""My own first Lyapunov coefficient at a design point, in mpmath (50 digits), plus a high-precision
check of the leading spectrum.  Kuznetsov (Elements of Applied Bifurcation Theory, eq. 3.20) with the
cubic term absent (mass action with at most bimolecular reactions):
    l1 = 1/(2*w) * Re[ <p, B(conj(q), (2i w I - A)^-1 B(q,q)) > - 2 <p, B(q, A^-1 B(q, conj(q))) > ]
Usage: python3 -I lyap_mine.py X key [s]"""
import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
import sys; sys.path.insert(0, __file__.rpartition("/")[0] or ".")
import json, numpy as np, mpmath as mp, mymodel as MM, exact_core as E, fast as Fm

mp.mp.dps = 50
D = _os.path.join(_HERE, '..', '..', 'studies', 'realistic-decoys') + '/'


def build(X, key, s=1.0):
    r = json.load(open(D + 'frontier.json'))[X][key]
    kon = r['kon_per_M_s'] / 1e9; koff = r['koff']
    x = Fm.ss(*r['free']); xX = x[Fm.IX[X]]
    z = s * r['alpha'] / kon; XZ = kon * xX * z / koff
    sp2, Nm, Ya, kv = Fm.ext(X, kon, koff)
    xe = np.concatenate([x, [z, XZ]])
    return r, sp2, Nm, Ya, kv, xe


def lyap(X, key, s=1.0):
    r, sp2, Nm, Ya, kv, xe = build(X, key, s)
    res = np.abs(Fm.rhs(xe, Nm, Ya, kv)).max()
    J = Fm.jac(xe, Nm, Ya, kv)
    # basis of the stoichiometric subspace (my own: QR of the stoichiometric matrix)
    U, sv, _ = np.linalg.svd(Nm)
    rk = int((sv > sv.max() * 1e-10).sum())
    V = U[:, :rk]
    A = mp.matrix((V.T @ J @ V).tolist())
    lamb, EL, ER = mp.eig(A, left=True, right=True)   # rows of EL are left eigenvectors
    i = min(range(len(lamb)), key=lambda j: abs(abs(mp.im(lamb[j])) - r['w']) + abs(mp.re(lamb[j])))
    lam = lamb[i]; w = mp.im(lam)
    if w < 0:
        w = -w
    q = mp.matrix([ER[k, i] for k in range(A.rows)])
    p = mp.matrix([mp.conj(EL[i, k]) for k in range(A.rows)])     # so that A^T p = conj(lam) p
    sc = sum(mp.conj(p[k]) * q[k] for k in range(A.rows))         # <p, q> = p^H q
    p = mp.matrix([p[k] / mp.conj(sc) for k in range(A.rows)])

    def B(u, v):
        """second derivative of the mass-action field, in reduced coordinates"""
        U = [sum(mp.mpf(V[a, b]) * u[b] for b in range(A.rows)) for a in range(len(xe))]
        W = [sum(mp.mpf(V[a, b]) * v[b] for b in range(A.rows)) for a in range(len(xe))]
        out = [mp.mpc(0)] * len(xe)
        for j in range(len(kv)):
            rs = [a for a in range(len(xe)) if Ya[j, a] > 0]
            if len(rs) == 2:
                a, b = rs
                t = kv[j] * (U[a] * W[b] + U[b] * W[a])
                for a2 in range(len(xe)):
                    if Nm[a2, j]:
                        out[a2] += Nm[a2, j] * t
            elif len(rs) == 1 and Ya[j, rs[0]] == 2:
                a = rs[0]
                t = 2 * kv[j] * U[a] * W[a]
                for a2 in range(len(xe)):
                    if Nm[a2, j]:
                        out[a2] += Nm[a2, j] * t
        return mp.matrix([sum(mp.mpf(V[a, b]) * out[a] for a in range(len(xe))) for b in range(A.rows)])

    I = mp.eye(A.rows)
    qc = mp.matrix([mp.conj(q[k]) for k in range(A.rows)])
    h11 = mp.lu_solve(A, B(q, qc))
    h20 = mp.lu_solve(2j * w * I - A, B(q, q))
    expr = sum(mp.conj(p[k]) * (B(qc, h20)[k] - 2 * B(q, h11)[k]) for k in range(A.rows))
    l1 = mp.re(expr) / (2 * w)
    lead = sorted(lamb, key=lambda z: -mp.re(z))
    return dict(X=X, key=key, s=s, residual=float(res), w=float(w), lam=str(lam), l1=float(l1),
                leading=[mp.nstr(z, 10) for z in lead[:4]],
                pq=str(sum(mp.conj(p[k]) * q[k] for k in range(A.rows))))


if __name__ == '__main__':
    X, key = sys.argv[1], sys.argv[2]
    s = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
    out = lyap(X, key, s)
    for k, v in out.items():
        print(f'  {k}: {v}')
    json.dump(out, open(f'lyap_mine_{X}_{key}.json', 'w'), indent=1)
