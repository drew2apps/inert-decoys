"""Polynomials that are nonnegative because they have no negative coefficient (positive orthant), for DFC and DFC_R.

Each entry: name, polynomial built from r_k, D_k (builder 1), expected number of terms.  E = -D6.
  D1..D4; lambda1/h = D3 r1 - D1 r3; the three brackets of Lemma R234(ii): r2 D2 - D4, r2(r2 D2 - D4) - 2E - 2 D2 r4,
  2 r2 D2 - 3 D4; r1^2 - 2 r2 and D1 r1 - D2; Delta3(r) = r1 r2 r3 - r3^2 - r1^2 r4 + r1 r5 and r2, r4 (parts of
  "r is Hurwitz"); and, on the DFC face, Gv, kappa = Gv^2 - GB0 and H3h used by the face argument.
Controls (each must show negative coefficients, otherwise this check FAILs): r2 D2 - 2 D4 r1 (both networks).
--plant flip : the bracket r2 D2 - D4 is replaced by r2 D2 - 2 D4 r1 (must FAIL).
"""
import sys, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
from lib import builder, dfc_face, runinfo as RI
plant = sys.argv[sys.argv.index('--plant') + 1] if '--plant' in sys.argv else None
EXP = {   # name: (DFC terms, DFC_R terms); None = not recorded
    'D1': (1, 2), 'D2': (10, 38), 'D3': (36, 244), 'D4': (61, 652),
    'D3r1-D1r3': (196, 2156), 'r2D2-D4': (217, 2618), 'r2(r2D2-D4)-2E-2D2r4': (1911, 57931), '2r2D2-3D4': (217, 2618),
    'r1^2-2r2': (21, 72), 'D1r1-D2': (1, 5), 'Delta3(r)': (3849, 115321), 'r2': (42, 169), 'r4': (79, 904)}
ok = True; info = {}
for j, net in enumerate(('DFC', 'DFC_R')):
    ctx, names, r, D = builder.build(net)
    E = -D[6]
    r1, r2, r3, r4, r5 = r[1:6]
    P = {'D1': D[1], 'D2': D[2], 'D3': D[3], 'D4': D[4], 'D3r1-D1r3': D[3] * r1 - D[1] * r3,
         'r2D2-D4': r2 * D[2] - D[4], 'r2(r2D2-D4)-2E-2D2r4': r2 * (r2 * D[2] - D[4]) - 2 * E - 2 * D[2] * r4,
         '2r2D2-3D4': 2 * r2 * D[2] - 3 * D[4], 'r1^2-2r2': r1 * r1 - 2 * r2, 'D1r1-D2': D[1] * r1 - D[2],
         'Delta3(r)': r1 * r2 * r3 - r3 * r3 - r1 * r1 * r4 + r1 * r5, 'r2': r2, 'r4': r4}
    if plant == 'flip':
        P['r2D2-D4'] = r2 * D[2] - 2 * D[4] * r1
    for k, p in P.items():
        n, neg = len(p), sum(1 for c in p.coeffs() if c < 0)
        good = neg == 0 and n > 0 and n == EXP[k][j]
        ok &= good
        info['%s %s' % (net, k)] = [n, neg]
        RI.log('%-6s %-24s terms %7d negative %6d %s' % (net, k, n, neg, '' if good else '  <-- FAIL'))
    ctl = r2 * D[2] - 2 * D[4] * r1
    cneg = sum(1 for c in ctl.coeffs() if c < 0)
    RI.log('%-6s control r2D2-2D4r1: terms %d negative %d (must be > 0)' % (net, len(ctl), cneg))
    ok &= cneg > 0
F = dfc_face.derive(need=())
for k, e in (('Gv', 217), ('kap', 5019), ('H3h', 2837)):
    n, neg = len(F[k]), sum(1 for c in F[k].coeffs() if c < 0)
    good = neg == 0 and n == e; ok &= good; info['DFC face ' + k] = [n, neg]
    RI.log('%-6s %-24s terms %7d negative %6d %s' % ('face', k, n, neg, '' if good else '  <-- FAIL'))
RI.finish(ok, plant=plant, counts=info)
