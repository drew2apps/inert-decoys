"""NINE + inert binder on MpE at the paper's exact saddle example.
Species order: M, Mp, Mpp, E, F, ME, MpE, MppF, MpF (+ Z, MpEZ). Reactions:
 M+E->ME (k1), ME->Mp+E (k2), Mp+E->MpE (k3), MpE->Mpp+E (k4),
 Mpp+F->MppF (k5), MppF->Mp+F (k6), Mp+F->MpF (k7), MpF->M+F (k8)."""
import sympy as sp
k = [2, 1, 1, sp.Rational(1,4), sp.Rational(1,2), sp.Rational(1,8), 16, 4]
x0 = [1, sp.Rational(1,4), 1, 2, 1, 4, 2, 4, 1]
def rhs(x, kon=0, koff=0, X=6):
    M, Mp, Mpp, E, F, ME, MpE, MppF, MpF = x[:9]
    r = [k[0]*M*E, k[1]*ME, k[2]*Mp*E, k[3]*MpE, k[4]*Mpp*F, k[5]*MppF, k[6]*Mp*F, k[7]*MpF]
    f = [-r[0]+r[7], r[1]-r[2]+r[5]-r[6], r[3]-r[4], -r[0]+r[1]-r[2]+r[3], -r[4]+r[5]-r[6]+r[7],
         r[0]-r[1], r[2]-r[3], r[4]-r[5], r[6]-r[7]]
    if len(x) > 9:
        z, xz = x[9], x[10]; b = kon*x[X]*z - koff*xz; f[X] -= b; f += [-b, b]
    return f
if __name__ == '__main__':
    assert all(sp.nsimplify(e) == 0 for e in rhs(x0))
    lam = sp.Symbol('lam'); ys = sp.symbols('y0:9')
    J = sp.Matrix(rhs(list(ys))).jacobian(ys).subs(dict(zip(ys, x0)))
    p = sp.Poly(sp.cancel((lam*sp.eye(9)-J).det()/lam**3), lam)
    Jc = J.copy(); Jc.row_del(6); Jc.col_del(6)
    r = sp.Poly(sp.cancel((lam*sp.eye(8)-Jc).det()/lam**2), lam)
    print('p', p.all_coeffs()); print('r', r.all_coeffs())
    import numpy as np
    pc = [float(c) for c in p.all_coeffs()]; rc = [float(c) for c in r.all_coeffs()]
    nR = lambda c: int(sum(np.real(np.roots(c)) > 1e-12))
    print('nR(p)=', nR(pc), 'nR(r)=', nR(rc))
    p0, r0 = pc[-1], rc[-1]; kstar = -p0/r0; print('p0,r0,kappa*', p0, r0, kstar)
    def ext(a, b):  # reduced extended: (lam+b) p + a r
        return np.polyadd(np.polymul([1, b], pc), np.multiply(a, np.concatenate([[0], rc]) if len(rc) == len(pc) else rc))
    for (a, b, lab) in [(1e-8, 1.0, 'alpha->0 (below ray)'), (1e8, 1.0, 'alpha->inf (above ray)'),
                        (0.5*kstar*1e6, 1e6, 'beta->inf, kappa<kappa*'), (2*kstar*1e6, 1e6, 'beta->inf, kappa>kappa*')]:
        c = np.polyadd(np.polymul([1, b], pc), a*np.array([0]+rc))
        print(lab, 'nR(ext)=', nR(c))
