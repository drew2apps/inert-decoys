"""Lemma A5 (fold lemma), Prop. never, Cor. dfc (r0 > 0 for MpE in every variant): coefficientwise certificates in the
flux chart, by two builders.

Flux chart: catalytic fluxes 1 (cycle through ME, MpF) and f (cycle through MpE, MppF), unbinding fluxes rho1..rho4 of
ME, MpE, MppF, MpF (>= 0; rho_i = 0 is the variant with step i irreversible).  In the package's convex coordinates this
is (c0, c1, c2, c3, c4, c5) = (1, f, rho1, rho2, rho3, rho4); all polynomials below are homogeneous in c, so their term
counts in the two coordinate systems are equal.
  A5:     C1 C3 a5 - a6 (C1 + C3),  C1 = (1 + rho1)(hM + hE + hME), C3 = (f + rho3)(hMpp + hF + hMppF):
          no negative coefficient, a term free of rho:  DFC_R 15,504 terms; at rho = 0 (DFC) 474 terms.
  never:  (hM + hE) d a6/d hME - a6|_{hME = 0}: no negative coefficient; DFC 29 terms, DFC_R 464 terms; mirror MppF:
          (hMpp + hF) d a6/d hMppF - a6|_{hMppF = 0}.
  dfc:    a6|_{hMpE = 0} has 8 terms in DFC, all positive; in DFC_R every negative monomial of a6 contains hMpE and hMpF;
          the same for MpF (mirror).
Builder 1 (lib/builder.py, memoised Laplace expansion in c-variables) and an independent Cauchy-Binet builder in the
flux chart (checks/indep/cauchy_binet.py, plain Python dicts) must give the same a5, a6 (after c -> flux chart).
Planted control --plant typo: the Cauchy-Binet builder with the product of MpF -> M + F changed to Mp + F (the
builders must disagree).
usage: python3 -I sign_lemmas.py [--plant typo]"""
import sys, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'checks', 'indep'))
import flint
from lib import builder, runinfo as RI
import cauchy_binet as CB
plant = sys.argv[sys.argv.index('--plant') + 1] if '--plant' in sys.argv else None
if plant == 'typo':
    CB.RX9[7] = ('MpF', 'Mp+F'); CB.RXR[7] = ('MpF', 'Mp+F')
ok = True; info = {}


def check(name, cond, **kw):
    global ok
    ok = ok and bool(cond)
    RI.log(('PASS ' if cond else 'FAIL ') + name + (' %s' % kw if kw else ''))


for net, cbnet in (('DFC', 'NINE'), ('DFC_R', 'NINE_R')):
    nm, ctx, a = builder.build_a(net)
    nc = 2 if net == 'DFC' else 6
    # flux chart: c0 -> 1, c1 -> f, c2..c5 -> r1..r4
    fl = ['f'] + (['r1', 'r2', 'r3', 'r4'] if net == 'DFC_R' else []) + nm[nc:]
    fctx = flint.fmpz_mpoly_ctx.get(tuple(fl), 'lex'); fg = dict(zip(fl, fctx.gens()))
    one = fctx.from_dict({}) + 1
    sub = [one, fg['f']] + ([fg['r1'], fg['r2'], fg['r3'], fg['r4']] if net == 'DFC_R' else []) + [fg[n] for n in nm[nc:]]
    A = [p.compose(*sub, ctx=fctx) for p in a]
    V, a6cb = CB.coeff(cbnet, 6); _, a5cb = CB.coeff(cbnet, 5)
    assert V == fl, (V, fl)
    same = all(fctx.from_dict(dict(d)) == A[k] for k, d in ((5, a5cb), (6, a6cb)))
    check('%s: a5, a6 from builder 1 equal the independent Cauchy-Binet expansion' % net, same, a5_terms=len(A[5]), a6_terms=len(A[6]))
    a5, a6 = A[5], A[6]
    h = lambda s: fg['h' + s]
    rho = ['r1', 'r2', 'r3', 'r4'] if net == 'DFC_R' else []
    def nneg(p): return sum(1 for c in p.coeffs() if c < 0)
    def rho_free(p): return not (p.subs({r: 0 for r in rho}) if rho else p).is_zero()
    C1 = (one + (fg['r1'] if rho else 0)) * (h('M') + h('E') + h('ME'))
    C3 = (fg['f'] + (fg['r3'] if rho else 0)) * (h('Mpp') + h('F') + h('MppF'))
    P = C1 * C3 * a5 - a6 * (C1 + C3)
    exp = 15504 if net == 'DFC_R' else 474
    check('%s: Lemma A5 certificate C1 C3 a5 - a6 (C1 + C3): %d terms, none negative, a term free of rho (expected %d)' % (net, len(P), exp),
          len(P) == exp and nneg(P) == 0 and rho_free(P))
    if rho:
        P0 = P.subs({r: 0 for r in rho})
        check('DFC_R: the A5 certificate at rho = 0 has 474 terms (the DFC certificate)', len(P0) == 474 and nneg(P0) == 0)
    for X, pair in (('ME', ('M', 'E')), ('MppF', ('Mpp', 'F'))):
        var = 'h' + X
        dX = a6.derivative(var); a60 = a6.subs({var: 0})
        check('%s: a6 affine in %s' % (net, var), dX.derivative(var).is_zero())
        Q = (h(pair[0]) + h(pair[1])) * dX - a60
        exp = 464 if net == 'DFC_R' else 29
        check('%s: Prop. never for %s: (h%s + h%s) da6/d%s - a6|_%s=0: %d terms, none negative (expected %d)' % (net, X, pair[0], pair[1], var, var, len(Q), exp),
              len(Q) == exp and nneg(Q) == 0 and rho_free(Q))
    for X, other in (('MpE', 'MpF'), ('MpF', 'MpE')):
        r0 = a6.subs({'h' + X: 0})
        if net == 'DFC':
            check('DFC: r0 = a6|_h%s=0 has 8 terms, all positive' % X, len(r0) == 8 and nneg(r0) == 0)
    if net == 'DFC_R':
        iE, iF = fl.index('hMpE'), fl.index('hMpF')
        negm = [m for m, c in zip(a6.monoms(), a6.coeffs()) if c < 0]
        check('DFC_R: every negative monomial of a6 contains hMpE and hMpF (%d negative of %d)' % (len(negm), len(a6)),
              all(m[iE] and m[iF] for m in negm) and len(negm) > 0)
RI.finish(ok, plant=plant)
