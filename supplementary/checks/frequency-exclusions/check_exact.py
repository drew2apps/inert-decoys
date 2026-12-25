"""check `frequency-exclusions` exact re-verification from the independent build checklib (sympy):
 E0 numeric cross-check of a_k against numpy charpoly of J at random points (both nets)
 E1 Lean literals a5NINE, a6NINE (NineLits.lean, c1 = 1, f = c2) equal check `frequency-exclusions`'s a5, a6 of NINE
 E2 clamped fold certificates (closed form), all six species, both nets; + b5(Mp) > 0, d5(ME), d5(MppF) > 0
 E3 limit fold d6 = 0 => d5 > 0 (M, Mpp) both nets
 E4 ME identity (hM + hE) d6 - b6 >= 0 coefficientwise (+ mirror), both nets
 E5 edge lemma: cert_NINE_M_Lam.json (sigma*Lam - mu*d6, Lam = b5 d5 - b6 d4) with check `frequency-exclusions`'s polynomials; Mpp by mirror
 E6 mirror: reaction set + a_k invariant; b,d of X -> b,d of mirror(X), all X
 E7 forged inputs must fail
"""
import sys, os, json, re, time, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp, numpy as np
import checklib as L
P0 = '../../results/frequency-exclusions'
ok = True
def rep(tag, good, extra=''):
    global ok; ok &= bool(good); print(f'{tag:58s} {"OK" if good else "FAIL"} {extra}', flush=True)
def nonneg(p, Vs):
    P = sp.Poly(sp.expand(p), *Vs); co = P.coeffs()
    return (not P.is_zero) and all(c >= 0 for c in co), len(co), sum(1 for c in co if c < 0)
H, C, HD = L.H, L.C, L.HD
SW = {'M': 'Mpp', 'Mpp': 'M', 'E': 'F', 'F': 'E', 'ME': 'MppF', 'MppF': 'ME', 'MpE': 'MpF', 'MpF': 'MpE', 'Mp': 'Mp'}
t0 = time.time()
for net in ['NINE', 'NINE_R']:
    G, a = L.coeffs(net); c = G['c']; Vs = list(H) + list(c); m = len(a) - 1
    rep(f'{net} reduced degree 6', m == 6)
    # E0 numeric charpoly
    rng = np.random.default_rng(28); bad = 0
    fa = sp.lambdify(Vs, a[1:], 'numpy'); fM = sp.lambdify(list(c), G['Mv'], 'numpy')
    for _ in range(50):
        hv = np.exp(rng.uniform(-1, 1, 9)); cv = np.exp(rng.uniform(-1, 1, len(c)))
        J = np.array(fM(*cv), float) @ np.diag(hv); p = np.poly(J)
        av = np.array(fa(*hv, *cv), float)
        bad += int(not (np.allclose(p[1:7], av, rtol=1e-8, atol=1e-10) and np.all(abs(p[7:]) < 1e-8 * max(1, abs(p).max()))))
    rep(f'{net} E0 a_k == charpoly(J) at 50 random points (3 zero roots)', bad == 0)
    v1 = c[0] + (c[2] if net == 'NINE_R' else 0); v5 = c[1] + (c[4] if net == 'NINE_R' else 0)
    hs = lambda *s: sum(HD[x] for x in s)
    BD = {X: L.bd(a, X) for X in L.SPEC}
    # E2 clamped
    cert = {'M': (hs('E', 'ME') * v1, 1), 'E': (hs('M', 'ME') * v1, 1), 'Mpp': (hs('F', 'MppF') * v5, 1),
            'F': (hs('Mpp', 'MppF') * v5, 1),
            'ME': (hs('M', 'E') * hs('Mpp', 'F', 'MppF') * v1 * v5, hs('M', 'E') * v1 + hs('Mpp', 'F', 'MppF') * v5),
            'MppF': (hs('Mpp', 'F') * hs('M', 'E', 'ME') * v5 * v1, hs('Mpp', 'F') * v5 + hs('M', 'E', 'ME') * v1)}
    for X, (sig, mu) in cert.items():
        b, d = BD[X]; g, nt, ng = nonneg(sig * b[5] - mu * b[6], Vs)
        rep(f'{net} E2 clamped fold {X}: sigma b5 - mu b6 >= 0', g, f'({nt} terms)')
        # does b6 actually vanish somewhere (lemma not vacuous)? b6 must have mixed signs
        cb6 = sp.Poly(b[6], *Vs).coeffs(); print(f'   b6({X}) coeff signs: +{sum(1 for x in cb6 if x>0)} -{sum(1 for x in cb6 if x<0)}')
    for X in L.SPEC:
        if X in cert: continue
        b, d = BD[X]; cb6 = sp.Poly(b[6], *Vs).coeffs(); cb5 = sp.Poly(b[5], *Vs).coeffs()
        print(f'   {X}: b6 neg coeffs {sum(1 for x in cb6 if x<0)} (of {len(cb6)}), b5 neg coeffs {sum(1 for x in cb5 if x<0)}')
    g, nt, _ = nonneg(BD['Mp'][0][5], Vs); rep(f'{net} E2 b5(Mp) all positive', g)
    for X in ['MpE', 'MpF']:
        g, nt, _ = nonneg(BD[X][0][6], Vs); rep(f'{net} E2 b6({X}) all positive', g)
    for X in ['ME', 'MppF']:
        g, nt, _ = nonneg(BD[X][1][5], Vs); rep(f'{net} E2 d5({X}) all positive', g, f'({nt} terms)')
    # E3 limit fold
    for X, sig in (('M', hs('Mpp', 'F', 'MppF') * v5), ('Mpp', hs('M', 'E', 'ME') * v1)):
        b, d = BD[X]; g, nt, _ = nonneg(sig * d[5] - d[6], Vs); rep(f'{net} E3 limit fold {X}: sigma d5 - d6 >= 0', g, f'({nt})')
        cd6 = sp.Poly(d[6], *Vs).coeffs(); print(f'   d6({X}) signs +{sum(1 for x in cd6 if x>0)} -{sum(1 for x in cd6 if x<0)}')
    # E4 ME identity
    for X, lin in (('ME', hs('M', 'E')), ('MppF', hs('Mpp', 'F'))):
        b, d = BD[X]; g, nt, _ = nonneg(lin * d[6] - b[6], Vs); rep(f'{net} E4 identity {X}: lin*d6 - b6 >= 0', g, f'({nt})')
    # E6 mirror
    sub = {HD[k]: HD[v] for k, v in SW.items()}
    cs = {c[0]: c[1], c[1]: c[0]}
    if net == 'NINE_R': cs.update({c[2]: c[4], c[4]: c[2], c[3]: c[5], c[5]: c[3]})
    sub.update(cs)
    canon = lambda side: tuple(sorted(side.split()))
    R1 = sorted((canon(x), canon(y)) for x, y in G['rx'])
    R2 = sorted((tuple(sorted(SW[s] for s in canon(x))), tuple(sorted(SW[s] for s in canon(y)))) for x, y in G['rx'])
    rep(f'{net} E6 mirror: reaction set invariant', R1 == R2)
    rep(f'{net} E6 mirror: a_k invariant', all(sp.expand(x.xreplace(sub) - x) == 0 for x in a))
    good = all(sp.expand(BD[X][0][k].xreplace(sub) - BD[SW[X]][0][k]) == 0 and
               sp.expand(BD[X][1][k].xreplace(sub) - BD[SW[X]][1][k]) == 0 for X in L.SPEC for k in range(7))
    rep(f'{net} E6 mirror: b_k,d_k(X) -> b_k,d_k(mirror X), all 9 X', good)
    # fluxes map: mirror of v-vector
    if net == 'NINE':
        # E1 Lean literals
        txt = open(P0 + '/lean/NineLits.lean').read()
        def lit(name):
            body = txt.split(f'def {name} : Poly := [')[1].split(']\n')[0] if False else txt.split(f'def {name} : Poly := ')[1].split('\ndef ')[0]
            terms = re.findall(r'\(\[([0-9, ]+)\],\s*(-?\d+)\)', body)
            V = [c[1]] + list(H)
            return sp.expand(sum(int(k) * sp.Mul(*[v ** int(e) for v, e in zip(V, ex.split(','))]) for ex, k in terms)), len(terms)
        for k in (5, 6):
            p, nt = lit(f'a{k}NINE'); rep(f'NINE E1 Lean literal a{k}NINE == check a{k}(c1=1)', sp.expand(p - a[k].subs(c[0], 1)) == 0, f'({nt} terms)')
        # E5 edge lemma certificate
        D = json.load(open(P0 + '/cert_NINE_M_Lam.json'))
        names = [f'h{s}' for s in L.SPEC] + ['c1', 'c2', 'u']
        Vm = list(H) + [c[0], c[1], sp.Symbol('u')]
        def frm(pairs):
            return sp.Add(*[sp.Rational(v) * sp.Mul(*[x ** e for x, e in zip(Vm, ex)]) for ex, v in pairs])
        sig = frm(D['sigma']); mu = frm(D['mu'])
        sigP = sp.Poly(sig, *Vs); rep('NINE E5 Lam cert: sigma > 0 coefficientwise, no u', all(x > 0 for x in sigP.coeffs()) and not sig.has(sp.Symbol('u')), f'({len(sigP.coeffs())} terms, mu {len(D["mu"])})')
        for X, sg, mm in (('M', sig, mu), ('Mpp', sig.xreplace(sub), mu.xreplace(sub))):
            b, d = BD[X]; Lam = b[5] * d[5] - b[6] * d[4]
            g, nt, ng = nonneg(sg * Lam - mm * d[6], Vs); rep(f'NINE E5 edge lemma {X}: sigma Lam - mu d6 >= 0', g, f'({nt} terms)')
        # E7 forgeries (must FAIL)
        b, d = BD['M']
        forg = {'M clamp sigma without hME': hs('E') * v1 * b[5] - b[6],
                'M clamp mu=3': hs('E', 'ME') * v1 * b[5] - 3 * b[6],
                'ME cert on MppF': cert['ME'][0] * BD['MppF'][0][5] - cert['ME'][1] * BD['MppF'][0][6],
                'Lam cert with d6 sign flipped': sig * (b[5] * d[5] - b[6] * d[4]) + mu * d[6],
                'limit M sigma without v5': hs('Mpp', 'F', 'MppF') * d[5] - d[6]}
        for k, f in forg.items():
            g, nt, ng = nonneg(f, Vs); rep(f'NINE E7 forgery refused: {k}', not g, f'(neg {ng})')
print(f'CHECK EXACT {"OK" if ok else "FAIL"} ({time.time() - t0:.0f} s)'); sys.exit(0 if ok else 1)
