"""check `markevich-no-hopf`: cross-check the exact symbolic char. polynomial (symb.py) against numpy eigenvalues of the independent
numeric reduced Jacobian (rmodel.py) at random rational points; and affine-in-h_6 structure."""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import flint; from fractions import Fraction as Fr
from symb import run; from rmodel import ss, Jred, kdict_to_vec, PAR
out, a = run({}, verbose=False)
rng = np.random.default_rng(7); worst = 0
for _ in range(20):
    lm, le, lf = rng.uniform(-1, 2, 3)
    m, e, f_ = [Fr(round(10 ** v, 6)).limit_denominator(10**6) for v in (lm, le, lf)]
    vals = [flint.fmpq(z.numerator, z.denominator) for z in (m, e, f_)]
    ai = np.array([float(c(*vals)) if len(c) else 0.0 for c in a])
    M = float(m * f_ * f_); x = ss(M, float(e), float(f_), PAR)
    ev = np.linalg.eigvals(Jred(x, kdict_to_vec(PAR)))
    an = np.real(np.poly(ev))
    worst = max(worst, np.max(np.abs(ai - an) / np.maximum(np.abs(ai), 1e-300)))
print('max rel diff symbolic vs numeric charpoly coefficients:', worst)
out2, a2 = run({}, verbose=False, symbolic=('h_6',))
degs = [max((mon[3] for mon, _ in c.terms()), default=0) for c in a2]
print('degree in h_6 of each charpoly coefficient (affine => <=1):', degs)
