"""Second implementation check (study `sign-lemmas-and-witnesses`): the Cauchy-Binet a5, a6 of NINE and NINE_R agree with the exact
characteristic polynomial (python-flint) of the numeric Jacobian at 40 random rational parameter points each
(polynomial identity testing; Berkowitz on the symbolic 9x9 matrix confirms NINE exactly, check_cb_sympy.py)."""
import sys, os, random; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import flint, cb
random.seed(7); ok = True
for net in ('NINE', 'NINE_R'):
    V, a6 = cb.coeff(net, 6); _, a5 = cb.coeff(net, 5); _, N, Y, flux = cb.net(net)
    nfx = len(V) - 9
    for _ in range(40):
        val = [Fr(random.randint(1, 97), random.randint(1, 97)) for _ in V]
        ev = lambda p: sum(c * __import__('math').prod([val[i] ** e for i, e in enumerate(m)]) for m, c in p.items())
        v = [ev(fl) for fl in flux]; h = val[nfx:]
        J = [[sum(N[i][r] * v[r] * Y[j][r] for r in range(len(v))) * h[j] for j in range(9)] for i in range(9)]
        cp = flint.fmpq_mat(9, 9, [flint.fmpq(e.numerator, e.denominator) for row in J for e in row]).charpoly().coeffs()
        cp = [Fr(int(c.p), int(c.q)) for c in cp]       # low -> high: coefficient of lam^(9-k) is cp[9-k]
        ok &= (cp[4] == ev(a5) and cp[3] == ev(a6) and cp[0] == cp[1] == cp[2] == 0)
    print(net, 'a5, a6 agree at 40 random points:', ok)
sys.exit(0 if ok else 1)
