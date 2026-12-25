"""Untrusted generator for the Lean sign lemmas (study `sign-lemmas-and-witnesses`). Writes lean/{NineLits,NineA6,NineA5,NineSigns,NineRSigns}.lean.
Literals for a5, a6 are computed by cb.py (Cauchy-Binet, cross-checked against sympy Berkowitz); for NINE the kernel
recomputes a5 and a6 from the reaction list (coeffF); for NINE_R the a6 literal is tied to the network in Python only."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cb
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'lean')
HDR = ['set_option maxRecDepth 100000', 'set_option maxHeartbeats 0', 'set_option Elab.async false', '']
lit = lambda p: '[' + ',\n  '.join('(%s, %d)' % (list(m), c) for m, c in sorted(p.items())) + ']'
def w(name, lines): open(os.path.join(D, name + '.lean'), 'w').write('\n'.join(lines) + '\n')
V9, a6 = cb.coeff('NINE', 6); _, a5 = cb.coeff('NINE', 5)
VR, a6R = cb.coeff('NINE_R', 6); _, a5R = cb.coeff('NINE_R', 5)
w('NineLits', ['import Nets', 'set_option maxHeartbeats 0', 'set_option maxRecDepth 100000', 'namespace HSign', '/-!Untrusted literals; see NineA6/NineA5. -/',
               'def a6NINE : Poly := ' + lit(a6), 'def a5NINE : Poly := ' + lit(a5),
               '/-- `a6` of NINE_R: tied to the network by two Python implementations only (exact, independently checked), not by the kernel -/',
               'def a6NINER : Poly := ' + lit(a6R), 'end HSign'])
for k, a in ((6, 'a6NINE'), (5, 'a5NINE')):
    w('NineA%d' % k, ['import NineLits'] + HDR + ['namespace HSign',
       '/-- `a_%d` of NINE computed in the kernel by Cauchy–Binet from the reaction list -/' % k,
       'theorem %s_eq : coeffF NINE %d = %s := by decide +kernel' % (a, k, a), 'end HSign'])
import math
def sub0(p, i): return {m: c for m, c in p.items() if m[i] == 0}
def deriv(p, i):
    out = {}
    for m, c in p.items():
        if m[i]:
            mm = list(m); mm[i] -= 1; out[tuple(mm)] = out.get(tuple(mm), 0) + c * m[i]
    return out
def lin(V, names):
    out = {}
    for t in names:
        m = [0] * len(V); m[V.index(t)] = 1; out[tuple(m)] = 1
    return out
def l1(p): return sum(abs(c) for c in p.values())
def idparams(V, terms):
    rad = [max(sum(max([m[j] for m in f] + [0]) for f in fs) for _, fs in terms) + 1 for j in range(len(V))]
    bnd = sum(abs(s) * math.prod(l1(f) for f in fs) for s, fs in terms)
    return rad, (2 * bnd).bit_length() + 1
def lean_var(nv, i): return 'var %d %d' % (nv, i)
def signs(V, A6, nmA6, net, kernel_link, A5=None, nmA5=None):
    nv = len(V); hi = lambda s: V.index('h' + s); tag = net.replace('_', '')
    L = []; lits = []
    tail = (lambda names: '  rw [%s]; decide +kernel' % ', '.join(names)) if kernel_link else (lambda names: '  decide +kernel')
    a6t = ('coeffF %s 6' % net) if kernel_link else nmA6
    for X in ('MpE', 'MpF'):
        L.append('/-- clamping %s: `a6 |_{h_%s = 0}` is nonzero with only positive coefficients -/' % (X, X))
        L.append('theorem clamp%s_%s : allPos (at0 %d (%s)) = true := by' % (X, tag, hi(X), a6t))
        L.append(tail(['%s_eq' % nmA6]))
    for X, q in (('ME', ('M', 'E')), ('MppF', ('Mpp', 'F'))):
        qq = lin(V, ['h' + q[0], 'h' + q[1]])
        P = cb.padd(cb.pmul(qq, deriv(A6, hi(X))), sub0(A6, hi(X)), -1)
        assert all(c > 0 for c in P.values())
        rad, bits = idparams(V, [(1, [qq, deriv(A6, hi(X))]), (-1, [sub0(A6, hi(X))]), (-1, [P])])
        pn = 'P%s_%s' % (X, tag); lits.append('def %s : Poly := %s' % (pn, lit(P)))
        qL = 'add (%s) (%s)' % (lean_var(nv, hi(q[0])), lean_var(nv, hi(q[1])))
        L.append('/-- `a6` is affine in h_%s and `(h_%s + h_%s) * d a6/d h_%s - a6|_{h_%s=0} = P` with `P` having only positive' % (X, q[0], q[1], X, X))
        L.append('    coefficients. So `a6|_{h_%s=0} > 0` forces `a6 > 0`: at a saddle the clamped determinant is `<= 0`. -/' % X)
        L.append('theorem never%s_%s : ((%s).all (fun t => t.1.getD %d 0 ≤ 1) && allPos %s' % (X, tag, a6t, hi(X), pn))
        L.append('    && idOK %s %d [(1, [%s, dvar %d (%s)]), (-1, [at0 %d (%s)]), (-1, [%s])]) = true := by'
                 % (rad, bits, qL, hi(X), a6t, hi(X), a6t, pn))
        L.append(tail(['%s_eq' % nmA6]))
    L.append('/-- every negative coefficient of `a6` is on a monomial containing both h_MpE and h_MpF -/')
    L.append('theorem a6neg_%s : (%s).all (fun t => decide (t.2 > 0) || (decide (t.1.getD %d 0 > 0) && decide (t.1.getD %d 0 > 0))) = true := by'
             % (tag, a6t, hi('MpE'), hi('MpF')))
    L.append(tail(['%s_eq' % nmA6]))
    if A5 is not None:
        f = lin(V, ['f']); c1 = lin(V, ['hM', 'hE', 'hME']); c3 = lin(V, ['hMpp', 'hF', 'hMppF'])
        P = cb.padd(cb.pmul(cb.pmul(f, c1), cb.pmul(c3, A5)), cb.pmul(A6, cb.padd(c1, cb.pmul(f, c3))), -1)
        assert P and all(c > 0 for c in P.values())
        terms = [(1, [f, c1, c3, A5]), (-1, [A6, c1]), (-1, [A6, f, c3]), (-1, [P])]
        rad, bits = idparams(V, terms)
        lits.append('def PA5_%s : Poly := %s' % (tag, lit(P)))
        fl = lean_var(nv, V.index('f'))
        c1l = 'add (add (%s) (%s)) (%s)' % tuple(lean_var(nv, V.index(x)) for x in ('hM', 'hE', 'hME'))
        c3l = 'add (add (%s) (%s)) (%s)' % tuple(lean_var(nv, V.index(x)) for x in ('hMpp', 'hF', 'hMppF'))
        a5t = ('coeffF %s 5' % net) if kernel_link else nmA5
        L.append('/-- Lemma A5: `f c1 c3 a5 = P + a6 (c1 + f c3)` with `P` nonzero, all coefficients positive;')
        L.append('    `c1 = hM + hE + hME`, `c3 = hMpp + hF + hMppF`. On the positive orthant: `a6 >= 0 => a5 > 0`. -/')
        L.append('theorem lemmaA5_%s : (allPos PA5_%s && idOK %s %d [(1, [%s, %s, %s, %s]), (-1, [%s, %s]), (-1, [%s, %s, %s]), (-1, [PA5_%s])]) = true := by'
                 % (tag, tag, rad, bits, fl, c1l, c3l, a5t, a6t, c1l, a6t, fl, c3l, tag))
        L.append(tail(['%s_eq' % nmA5, '%s_eq' % nmA6]))
    return L, lits
L9, lits9 = signs(V9, a6, 'a6NINE', 'NINE', True, a5, 'a5NINE')
LR, litsR = signs(VR, a6R, 'a6NINER', 'NINE_R', False)
w('NineCerts', ['import NineLits', 'set_option maxHeartbeats 0', 'set_option maxRecDepth 100000', 'namespace HSign',
                '/-! Untrusted certificate polynomials (study `sign-lemmas-and-witnesses` generator). -/'] + lits9 + litsR + ['end HSign'])
w('NineSigns', ['import NineA6', 'import NineA5', 'import NineCerts'] + HDR + ['namespace HSign',
   '/-!Sign lemmas behind Corollary D1 for NINE. Every statement is about',
   '    `coeffF NINE k`, the kernel-computed Cauchy–Binet coefficients of the characteristic polynomial. -/'] + L9 + ['end HSign'])
# NINE_R: one module per theorem (peak memory)
blocks, cur = [], []
for line in LR:
    cur.append(line)
    if line.startswith('  decide +kernel') or line.startswith('  rw ['):
        blocks.append(cur); cur = []
names = []
for i, b in enumerate(blocks):
    nm = 'NineRSigns%d' % i; names.append(nm)
    w(nm, ['import NineCerts'] + HDR + ['namespace HSign',
       '/-!NINE_R sign lemma, stated for the literal `a6NINER`: kernel-checked for the',
       '    statement about the literal; `a6NINER = a6` of NINE_R is checked by two Python implementations only. -/'] + b + ['end HSign'])
w('NineRSigns', ['import ' + nm for nm in names])
print('ok', len(a6), len(a5), len(a6R), len(a5R))
