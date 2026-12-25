"""Check: for q monic of degree m, p = lam*q (degree s=m+1): Delta_k(p) = Delta_k(q) for k<=s-2,
and Delta_{s-1}(p) = q0 * Delta_{s-2}(q), where q0 = q(0). Hurwitz dets of monic poly a0=1,a1..as."""
import sympy as sp
def hurwitz(a, k):  # a = [a0..as]
    s = len(a)-1
    M = sp.Matrix(k, k, lambda i, j: a[2*(j+1)-(i+1)] if 0 <= 2*(j+1)-(i+1) <= s else 0)
    return sp.expand(M.det())
ok = True
for m in range(1, 7):
    q = [sp.Integer(1)] + list(sp.symbols(f'q1:{m+1}'))
    p = q + [sp.Integer(0)]
    s = m + 1
    for k in range(1, s-1):
        ok &= sp.expand(hurwitz(p, k) - hurwitz(q, k)) == 0
    dq = hurwitz(q, s-2) if s-2 >= 1 else sp.Integer(1)
    ok &= sp.expand(hurwitz(p, s-1) - q[-1]*dq) == 0
    print(m, ok)
print('ALL OK' if ok else 'FAIL')
