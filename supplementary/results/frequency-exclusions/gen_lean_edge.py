"""NOT BUILT (the kernel run of the edge identity was killed for memory, 8 GB machine; the generated files were removed).
Untrusted generator for lean/{NineA4Lit,NineA4,S11EdgeLits,S11Edge}.lean (NINE only, study `sign-lemmas-and-witnesses` variable order
[f, hM, hMp, hMpp, hE, hF, hME, hMpE, hMppF, hMpF], cycle fluxes 1 and f).
 * a4 literal + kernel theorem coeffF NINE 4 = a4NINE.
 * limit fold lemma for M (Mpp by mirror): sigma*d5 - d6 = P >= 0, sigma = f (hMpp + hF + hMppF) [mirror: hM+hE+hME].
 * edge lemma for M (Mpp by mirror): sigma*(b5 d5 - b6 d4) - mu*d6 - P = 0 (Kronecker), sigma > 0, P >= 0, P != 0,
 with b_k = at0 hX a_k, d_k = dvar hX a_k, plus affinity checks (deg_hX a_k <= 1, k = 4, 5, 6).
The certificate sigma, mu for M is read from cert_NINE_M_Lam.json (clib coordinates [h..., c1, c2, u]) and
dehomogenised (c1 = 1, c2 = f); the Mpp one is its mirror image (computed here, then checked by the kernel)."""
import os, sys, json, math
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'sign-lemmas-and-witnesses'))
import cb
L = os.path.join(HERE, 'lean')
V, a4 = cb.coeff('NINE', 4); _, a5 = cb.coeff('NINE', 5); _, a6 = cb.coeff('NINE', 6)
nv = len(V); hi = lambda s: V.index('h' + s)
SP = ['M', 'Mp', 'Mpp', 'E', 'F', 'ME', 'MpE', 'MppF', 'MpF']
SW = {'M': 'Mpp', 'Mpp': 'M', 'E': 'F', 'F': 'E', 'ME': 'MppF', 'MppF': 'ME', 'MpE': 'MpF', 'MpF': 'MpE', 'Mp': 'Mp'}
lit = lambda p: '[' + ',\n  '.join('(%s, %d)' % (list(m), c) for m, c in sorted(p.items())) + ']'


def sub0(p, i): return {m: c for m, c in p.items() if m[i] == 0}


def deriv(p, i):
    out = {}
    for m, c in p.items():
        if m[i]:
            mm = list(m); mm[i] -= 1; out[tuple(mm)] = out.get(tuple(mm), 0) + c * m[i]
    return out


def padd(p, q, s=1):
    out = dict(p)
    for m, c in q.items():
        out[m] = out.get(m, 0) + s * c
        if out[m] == 0: del out[m]
    return out


def pmul(p, q):
    out = {}
    for a, x in p.items():
        for b, y in q.items():
            m = tuple(i + j for i, j in zip(a, b)); out[m] = out.get(m, 0) + x * y
    return {m: c for m, c in out.items() if c}


def l1(p): return sum(abs(c) for c in p.values())


def idparams(terms):
    rad = [max(sum(max([m[j] for m in f] + [0]) for f in fs) for _, fs in terms) + 1 for j in range(nv)]
    bnd = sum(abs(s) * math.prod(l1(f) for f in fs) for s, fs in terms)
    return rad, (2 * bnd).bit_length() + 1


def mirror_poly(p, cdeg):
    """apply M<->Mpp ... and c1<->c2 to a polynomial in the sign-lemma coordinates of fixed c-degree cdeg (f = c2/c1)."""
    out = {}
    for m, c in p.items():
        e = [0] * nv
        e[0] = cdeg - m[0]
        for s in SP: e[hi(SW[s])] = m[hi(s)]
        out[tuple(e)] = out.get(tuple(e), 0) + c
    return out


def from_clib(pairs, den):
    """clib exponent [h(9), c1, c2, u] -> sign-lemma coordinates [f, h(9)]; returns (poly, c-degree)."""
    out = {}; cd = set()
    for e, v in pairs:
        assert e[11] == 0
        m = tuple([e[10]] + list(e[:9])); out[m] = out.get(m, 0) + int(Fr(v) * den); cd.add(e[9] + e[10])
    assert len(cd) == 1
    return out, cd.pop()


cert = json.load(open(os.path.join(HERE, 'cert_NINE_M_Lam.json')))
den = 1
for _, v in cert['sigma'] + cert['mu']: den = den * Fr(v).denominator // math.gcd(den, Fr(v).denominator)
sigM, cs = from_clib(cert['sigma'], den); muM, cm = from_clib(cert['mu'], den)
lines = ['import NineA4', 'import NineA5', 'import NineA6', 'set_option maxRecDepth 100000', 'set_option maxHeartbeats 0',
         'set_option Elab.async false', '', 'namespace HSign',
         '/-!Edge and limit-fold lemmas for X = M and X = Mpp on NINE.',
         '    `b_k = a_k|_{h_X=0}`, `d_k = d a_k/d h_X`, with `a_k = coeffF NINE k` (kernel Cauchy-Binet). -/']
lits = []
# affinity checks are part of each theorem
for X in ('M', 'Mpp'):
    i = hi(X)
    if X == 'M':
        sig, mu = sigM, muM; csig, cmu = cs, cm
        sigL = {tuple([1] + [1 if s == t else 0 for t in SP]): 1 for s in ('Mpp', 'F', 'MppF')}      # f (hMpp+hF+hMppF)
    else:
        sig, mu = mirror_poly(sigM, cs), mirror_poly(muM, cm)
        sigL = {tuple([0] + [1 if s == t else 0 for t in SP]): 1 for s in ('M', 'E', 'ME')}          # hM+hE+hME
    b4, b5, b6 = sub0(a4, i), sub0(a5, i), sub0(a6, i); d4, d5, d6 = deriv(a4, i), deriv(a5, i), deriv(a6, i)
    # limit fold lemma: sigL*d5 - d6 >= 0
    PL = padd(pmul(sigL, d5), d6, -1); assert all(c >= 0 for c in PL.values()) and PL
    # edge lemma
    Lam = padd(pmul(b5, d5), pmul(b6, d4), -1)
    P = padd(pmul(sig, Lam), pmul(mu, d6), -1)
    assert all(c >= 0 for c in P.values()) and P, ('edge cert fails', X, sum(1 for c in P.values() if c < 0))
    assert all(c > 0 for c in sig.values())
    terms = [(1, [sig, b5, d5]), (-1, [sig, b6, d4]), (-1, [mu, d6]), (-1, [P])]
    rad, bits = idparams(terms)
    tg = X
    def chunked(name, p, n=300):
        items = sorted(p.items()); parts = [dict(items[j:j + n]) for j in range(0, len(items), n)]
        out = ['def %s_%d : Poly := %s' % (name, j, lit(q)) for j, q in enumerate(parts)]
        out.append('def %s : Poly := %s' % (name, ' ++ '.join('%s_%d' % (name, j) for j in range(len(parts)))))
        return out
    lits += chunked('sigLam' + tg, sig) + chunked('muLam' + tg, mu) + chunked('PLam' + tg, P) + ['def sigLim%s : Poly := %s' % (tg, lit(sigL))]
    aff = ' && '.join('(coeffF NINE %d).all (fun t => t.1.getD %d 0 ≤ 1)' % (k, i) for k in (4, 5, 6))
    lines += ['/-- limit fold lemma, X = %s: `sigma * d5 - d6` has no negative coefficient and is nonzero; so `d6 = 0 => d5 > 0`. -/' % X,
              'theorem limitFold%s_NINE : (allPos sigLim%s && allNonneg (sub (mul sigLim%s (dvar %d (coeffF NINE 5))) (dvar %d (coeffF NINE 6)))'
              ' && !(sub (mul sigLim%s (dvar %d (coeffF NINE 5))) (dvar %d (coeffF NINE 6))).isEmpty) = true := by' % (X, tg, tg, i, i, tg, i, i),
              '  rw [a5NINE_eq, a6NINE_eq]; decide +kernel',
              '/-- edge lemma, X = %s: `sigma*(b5 d5 - b6 d4) - mu*d6 = P`, sigma > 0, P >= 0 nonzero (Kronecker identity),' % X,
              '    a_4, a_5, a_6 affine in h_X.  So on `d6 = 0`: `Lam = b5 d5 - b6 d4 > 0`. -/',
              'theorem edge%s_NINE : (%s && allPos sigLam%s && allNonneg PLam%s && !PLam%s.isEmpty' % (X, aff, tg, tg, tg),
              '    && idOK %s %d [(1, [sigLam%s, at0 %d (coeffF NINE 5), dvar %d (coeffF NINE 5)]), (-1, [sigLam%s, at0 %d (coeffF NINE 6), dvar %d (coeffF NINE 4)]), (-1, [muLam%s, dvar %d (coeffF NINE 6)]), (-1, [PLam%s])]) = true := by'
              % (rad, bits, tg, i, i, tg, i, i, tg, i, tg),
              '  rw [a4NINE_eq, a5NINE_eq, a6NINE_eq]; decide +kernel']
    print(X, 'limit P terms', len(PL), 'edge: sigma', len(sig), 'mu', len(mu), 'P', len(P), 'rad', rad, 'bits', bits)
open(os.path.join(L, 'NineA4Lit.lean'), 'w').write('\n'.join(['import Nets', 'set_option maxHeartbeats 0', 'set_option maxRecDepth 100000', 'namespace HSign',
    '/-!Untrusted literal; tied to the network by NineA4. -/', 'def a4NINE : Poly := ' + lit(a4), 'end HSign']) + '\n')
open(os.path.join(L, 'NineA4.lean'), 'w').write('\n'.join(['import NineA4Lit', 'set_option maxRecDepth 100000', 'set_option maxHeartbeats 0', 'set_option Elab.async false', '',
    'namespace HSign', '/-- `a_4` of NINE computed in the kernel by Cauchy–Binet from the reaction list -/',
    'theorem a4NINE_eq : coeffF NINE 4 = a4NINE := by decide +kernel', 'end HSign']) + '\n')
open(os.path.join(L, 'S11EdgeLits.lean'), 'w').write('\n'.join(['import Nets', 'set_option maxHeartbeats 0', 'set_option maxRecDepth 100000', 'namespace HSign',
    '/-!Untrusted certificate literals. -/'] + lits + ['end HSign']) + '\n')
lines.insert(0, 'import S11EdgeLits')
open(os.path.join(L, 'S11Edge.lean'), 'w').write('\n'.join(lines + ['end HSign']) + '\n')
