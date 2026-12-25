"""Polynomial identities used in the written proofs (classification paper), checked symbolically (sympy, exact):
  Lemma 4.1: Q = (lambda^2 + w^2) S, S a general real quartic: Delta5(Q) = 0 and q6 Delta3(Q) = w^2 Delta4(Q);
  Lemma 4.8: A S + B Xi = D (A^2 + x B^2) with S = A D - B C, Xi = A C + x B D;
  Prop. B.1: R = C - ((r2 - r3/r1 - x)/r1) D = -L/r1^2; S = D (A - l C) - C (B - l D); r5 B - a4 D = x (e0 - tau0 x);
      T = r5 A - a4 C = Y + y4 x + w2 x^2 + a4 x^3;  r5 Delta3 T = Delta3 Y D + K1 x L + K2 x + r5 Delta3 a4 x^3;
  Lemma B.2(i): r1 A - a1 D = lambda0 - lambda1 x; P_delta = r1 (r3^2 - 2 r1 r5) l1 (L3 - t_delta) with
      L3 = (d1^3 + d2^3)/(d1^2 + d2^2) = r3 (r3^2 - 3 r1 r5)/(r1 (r3^2 - 2 r1 r5)) for the roots d1, d2 of D;
  Lemma B.2(ii): at x = beta2 (x^2 = a2 x - a4), C reduces to mu0 + mu1 x;
  Prop. B.3: D - r1 B_r = (r1 r2 - r3) x - (r1 r4 - r5) and r1 C + x D = (r1 r2 - r3) x^2 - (r1 r4 - r5) x + r1 r6;
  (window): at the fold (a_k = r_k + h D_k, r6 + h D6 = 0) A = D + h Do, B = B_r - h varpi and
      S = D^2 + x B_r^2 - r6 B_r + h (W + r6 varpi), W = D Do - x varpi B_r;
  Prop. B.4: G_v W1 = W3 + G Q0 - G^2 Q2 (with W1, W3, kappa as defined) and the Fourier-Motzkin expansion of Q;
  Lemma B.6: r1 Do - D1 D = l0 - l1 x, N = l1^2 D(t_delta) = r5 l1^2 - r3 l0 l1 + r1 l0^2 = r1 Res_x(D, Do);
  App. D item 5: r1 (r3 x - r5) S = (-D) Psi3 + x^2 B L, and theta0 Psi3 + a5 v~ l = a1 x v~ (Tq - theta0 x) + theta0 u~ B;
  Lemma 5.1: the aggregated form of P equals sum_T c_T x_T for n = 1..5 (c_T from det W det Z).
Planted control --plant window: the factor r6 varpi of (window) replaced by 2 r6 varpi: must FAIL.
usage: python3 -I identities.py [--plant window]"""
import sys, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'checks', 'nsite', 'checks'))
import sympy as sp
from lib import runinfo as RI
plant = sys.argv[sys.argv.index('--plant') + 1] if '--plant' in sys.argv else None
ok = True
def check(name, expr):
    global ok
    good = sp.expand(sp.together(expr)) == 0 if not isinstance(expr, bool) else expr
    ok = ok and good; RI.log(('PASS ' if good else 'FAIL ') + name)
def hurwitz(cf, k):          # cf: coefficients high -> low (cf[0] leading)
    n = len(cf) - 1
    return sp.Matrix(k, k, lambda i, j: cf[2 * (j + 1) - (i + 1)] if 0 <= 2 * (j + 1) - (i + 1) <= n else 0).det()
lam, w, x, h, l = sp.symbols('lambda w x h l')
s = sp.symbols('s0:5')
Qp = sp.Poly(sp.expand((lam ** 2 + w ** 2) * sum(s[i] * lam ** (4 - i) for i in range(5))), lam)
qc = Qp.all_coeffs()
check('Lemma 4.1: Delta5(Q) = 0', hurwitz(qc, 5))
check('Lemma 4.1: q6 Delta3(Q) = w^2 Delta4(Q)', qc[6] * hurwitz(qc, 3) - w ** 2 * hurwitz(qc, 4))
A, B, C, D = sp.symbols('A B C D')
check('Lemma 4.8 (I1): A S + B Xi = D (A^2 + x B^2)', A * (A * D - B * C) + B * (A * C + x * B * D) - D * (A ** 2 + x * B ** 2))
r = sp.symbols('r0:7'); a = sp.symbols('a0:6'); Dk = sp.symbols('D0:7')
r1, r2, r3, r4, r5, r6 = r[1:]
a1, a2, a3, a4, a5 = a[1:]
Ax = a5 - a3 * x + a1 * x ** 2; Bx = a4 - a2 * x + x ** 2; Cx = r6 - r4 * x + r2 * x ** 2 - x ** 3; Dx = r5 - r3 * x + r1 * x ** 2
Sx = Ax * Dx - Bx * Cx
N0 = r1 * r2 * r5 - r3 * r5 - r1 ** 2 * r6; D3 = r1 * r2 * r3 - r3 ** 2 - r1 ** 2 * r4 + r1 * r5; L = N0 - D3 * x
check('Prop. B.1: R = C - ((r2 - r3/r1 - x)/r1) D = -L/r1^2', Cx - ((r2 - r3 / r1 - x) / r1) * Dx + L / r1 ** 2)
check('Prop. B.1: S = D (A - l C) - C (B - l D)', Sx - (Dx * (Ax - l * Cx) - Cx * (Bx - l * Dx)))
e0 = a4 * r3 - a2 * r5; tau0 = a4 * r1 - r5
check('Prop. B.1: r5 B - a4 D = x (e0 - tau0 x)', r5 * Bx - a4 * Dx - x * (e0 - tau0 * x))
Y = a5 * r5 - a4 * r6; y4 = a4 * r4 - a3 * r5; w2 = a1 * r5 - a4 * r2
T = r5 * Ax - a4 * Cx
check('Prop. B.1: T = r5 A - a4 C = Y + y4 x + w2 x^2 + a4 x^3', T - (Y + y4 * x + w2 * x ** 2 + a4 * x ** 3))
K1 = r1 * Y - r5 * w2; K2 = D3 * (r5 * y4 + r3 * Y) - N0 * K1
check('Prop. B.1: r5 Delta3 T = Delta3 Y D + K1 x L + K2 x + r5 Delta3 a4 x^3', r5 * D3 * T - (D3 * Y * Dx + K1 * x * L + K2 * x + r5 * D3 * a4 * x ** 3))
lam1_, lam0_ = a3 * r1 - a1 * r3, a5 * r1 - a1 * r5
check('Lemma B.2(i): r1 A - a1 D = lambda0 - lambda1 x', r1 * Ax - a1 * Dx - (lam0_ - lam1_ * x))
d1, d2 = sp.symbols('d1 d2')
L3 = (d1 ** 3 + d2 ** 3) / (d1 ** 2 + d2 ** 2)
sub = {r3: r1 * (d1 + d2), r5: r1 * d1 * d2}
check('Lemma B.2(i): L3 = r3 (r3^2 - 3 r1 r5)/(r1 (r3^2 - 2 r1 r5)) for the roots of D', (L3 - (r3 * (r3 ** 2 - 3 * r1 * r5) / (r1 * (r3 ** 2 - 2 * r1 * r5)))).subs(sub))
l1s, l0s = sp.symbols('ell1 ell0'); td = l0s / l1s
Pd = l1s * r3 * (r3 ** 2 - 3 * r1 * r5) - r1 * l0s * (r3 ** 2 - 2 * r1 * r5)
check('Lemma B.2(i): P_delta = r1 (r3^2 - 2 r1 r5) l1 (L3 - t_delta)', Pd - r1 * (r3 ** 2 - 2 * r1 * r5) * l1s * (r3 * (r3 ** 2 - 3 * r1 * r5) / (r1 * (r3 ** 2 - 2 * r1 * r5)) - td))
mu1 = a4 - r4 - a2 * (a2 - r2); mu0 = r6 + (a2 - r2) * a4
check('Lemma B.2(ii): C = mu0 + mu1 x modulo x^2 = a2 x - a4', sp.rem(sp.Poly(Cx - (mu0 + mu1 * x), x), sp.Poly(x ** 2 - a2 * x + a4, x)).as_expr())
Br = r4 - r2 * x + x ** 2
check('Prop. B.3: D - r1 B_r = (r1 r2 - r3) x - (r1 r4 - r5)', Dx - r1 * Br - ((r1 * r2 - r3) * x - (r1 * r4 - r5)))
check('Prop. B.3: r1 C + x D = (r1 r2 - r3) x^2 - (r1 r4 - r5) x + r1 r6', r1 * Cx + x * Dx - ((r1 * r2 - r3) * x ** 2 - (r1 * r4 - r5) * x + r1 * r6))
Do = Dk[5] - Dk[3] * x + Dk[1] * x ** 2; vp = Dk[2] * x - Dk[4]
af = {a1: r1 + h * Dk[1], a2: r2 + h * Dk[2], a3: r3 + h * Dk[3], a4: r4 + h * Dk[4], a5: r5 + h * Dk[5]}
Af, Bf = Ax.subs(af), Bx.subs(af)
check('(window): A = D + h Do and B = B_r - h varpi at the fold', (Af - (Dx + h * Do)) ** 2 + (Bf - (Br - h * vp)) ** 2)
Wq = Dx * Do - x * vp * Br
fac = 2 if plant == 'window' else 1
check('(window): S = D^2 + x B_r^2 - r6 B_r + h (W + r6 varpi), C = r6 - x B_r', (Af * Dx - Bf * (r6 - x * Br)) - (Dx ** 2 + x * Br ** 2 - r6 * Br + h * (Wq + fac * r6 * vp)))
G, Gv, Q0, Q1, Q2, Q3, Q4, al, ss, y = sp.symbols('G G_v Q0 Q1 Q2 Q3 Q4 alpha s y')
kap = Gv ** 2 - G; W1 = G * Q1 + Gv * Q0; W3 = G * (G * Q2 + Gv * Q1) + kap * Q0
check('Prop. B.4: G_v W1 = W3 + G Q0 - G^2 Q2', Gv * W1 - (W3 + G * Q0 - G ** 2 * Q2))
Qy = Q0 + Q1 * y + Q2 * y ** 2 + Q3 * y ** 3 + Q4 * y ** 4
check('Prop. B.4: Fourier-Motzkin expansion of Q', Qy - ((al + ss * y) * (G - Gv * y + y ** 2) + (Q0 - al * G) + (Q1 + al * Gv - ss * G) * y
                                                   + (Q2 - al + ss * Gv) * y ** 2 + (Q3 - ss) * y ** 3 + Q4 * y ** 4))
l1e = Dk[3] * r1 - Dk[1] * r3; l0e = Dk[5] * r1 - Dk[1] * r5
check('Lemma B.6: r1 Do - D1 D = l0 - l1 x', r1 * Do - Dk[1] * Dx - (l0e - l1e * x))
Nn = r5 * l1e ** 2 - r3 * l0e * l1e + r1 * l0e ** 2
check('Lemma B.6: N = l1^2 D(t_delta)', l1e ** 2 * Dx.subs(x, l0e / l1e) - Nn)
check('Lemma B.6: N = r1 Res_x(D, Do)', Nn - r1 * sp.resultant(Dx, Do, x))
ut = -r3 * x ** 2 + r1 * r4 * x - r1 * r6; vt = r1 * (r3 * x - r5); Psi3 = ut * Bx - vt * Ax
check('App. D item 5: r1 (r3 x - r5) S = (-D) Psi3 + x^2 B L', r1 * (r3 * x - r5) * Sx - ((-Dx) * Psi3 + x ** 2 * Bx * L))
th0, th1, Tq = a1 * a4 - a5, a1 * a2 - a3, a3 * a4 - a2 * a5
check('App. D item 5(b): theta0 Psi3 + a5 v~ l = a1 x v~ (Tq - theta0 x) + theta0 u~ B', th0 * Psi3 + a5 * vt * (th0 - th1 * x) - (a1 * x * vt * (Tq - th0 * x) + th0 * ut * Bx))
import nsite_closed_form as NC
for n in range(1, 6):
    sp_ = NC.species(n); X = {s_: sp.Symbol('x_' + s_) for s_ in sp_}
    tot = sum(v * X[t[0]] * X[t[1]] * X[t[2]] for T_, v in NC.cT(n).items() for t in [tuple(T_)])
    M_ = [X['M%d' % i] for i in range(n + 1)]; Cc = [X['M%dE' % b] for b in range(n)]; Dd = [X['M%dF' % c] for c in range(1, n + 1)]
    SM, mu, SC, be = sum(M_), sum(i * m for i, m in enumerate(M_)), sum(Cc), sum(b * c for b, c in enumerate(Cc))
    SD, de = sum(Dd), sum((c - 1) * d for c, d in zip(range(1, n + 1), Dd))
    E, F = X['E'], X['F']
    agg = E * F * (SM + SC + SD) + E * (mu * SD - SM * de) + F * (SM * (be + SC) - mu * SC) + (SM + E + F) * (be * SD - SC * de)
    check('Lemma 5.1: aggregated form = sum_T c_T x_T (n = %d)' % n, tot - agg)
RI.finish(ok, plant=plant)
