"""Fold lemma on all 16 binding-reversibility variants: the NINE_R certificate
P_R = C1 C3 a5 - a6 (C1 + C3), C1 = (1+r1)(hM+hE+h1), C3 = (f+r3)(hMpp+hF+h3), in the chart where the reverse
fluxes r1..r4 >= 0 are variables (r_i = 0 is the face where binding step i is irreversible). Check: P_R has no
negative coefficient, and P_R|_{r=0} has a positive coefficient (so P_R > 0 on every face). Uses r2_verify's j6."""
import sys, os, time
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '../../studies/dual-futile-cycle-hopf-search')))
import sympy as sp, flint
from r2_verify import j6, coeffs
t0 = time.time()
nR = ['f', 'r1', 'r2', 'r3', 'r4', 'hM', 'hMp', 'hMpp', 'hE', 'hF', 'h1', 'h2', 'h3', 'h4']
f, r1, r2, r3, r4, hM, hMp, hMpp, hE, hF, h1, h2, h3, h4 = SR = sp.symbols(nR, positive=True)
g1, g2, g3, g4 = 1 + r1, f + r2, f + r3, 1 + r4
J = j6((g1*hM, g2*hMp, g3*hMpp, g4*hMp), (g1*hE, g2*hE, g3*hF, g4*hF), (g1*h1, g2*h2, g3*h3, g4*h4), (h1, f*h2, f*h3, h4))
ctx, a = coeffs(J, SR, nR)
G = dict(zip(nR, ctx.gens()))
C1 = (1 + G['r1'])*(G['hM'] + G['hE'] + G['h1']); C3 = (G['f'] + G['r3'])*(G['hMpp'] + G['hF'] + G['h3'])
P = C1*C3*a[5] - a[6]*(C1 + C3)
neg = sum(1 for c in P.coeffs() if c < 0)
P0 = P.subs({'r1': 0, 'r2': 0, 'r3': 0, 'r4': 0})
print('P_R terms', len(P), 'negative', neg, '| at r=0:', len(P0), 'terms, negative', sum(1 for c in P0.coeffs() if c < 0),
      '| time %.1fs' % (time.time() - t0))
print('ALL FACES OK' if neg == 0 and len(P0) > 0 and all(c > 0 for c in P0.coeffs()) else 'FAIL')
