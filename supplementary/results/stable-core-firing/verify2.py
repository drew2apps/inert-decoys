"""Independent check (sympy only; no study-Q / flint code) of stable-core decoy Hopf witnesses.
For each witness: build mass-action ODE from the reaction list and rate constants; check
 (1) x is a steady state of the extended network (exactly);
 (2) CORE (network without Z, XZ) at the same x: reduced characteristic polynomial is Hurwitz (all coefficients and
 all Hurwitz determinants > 0) => the core steady state is linearly stable on its stoichiometric class;
 (3) extended characteristic polynomial = l^k * (l^2 + w^2) * g(l) with g Hurwitz (other roots stable);
 (4) transversality: d/d(alpha) of the pair's real part is nonzero, alpha = kon * Z (Z_free varied at fixed rates?)
 -- here we check simple root: g(i w) != 0 (pair is simple).
Usage: python3 -I verify2.py file.json [file2.json ...]"""
import sys, json
import sympy as sp

def ode(species, reactions, k):
    X = sp.symbols('x0:%d' % len(species))
    ix = {s: i for i, s in enumerate(species)}
    f = [0] * len(species)
    for (lhs, rhs), kk in zip(reactions, k):
        rate = sp.Rational(kk)
        for s in lhs.split('+'): rate *= X[ix[s]]
        for s in lhs.split('+'): f[ix[s]] -= rate
        for s in rhs.split('+'): f[ix[s]] += rate
    return X, f

def red_charpoly(species, reactions, k, x):
    X, f = ode(species, reactions, k)
    sub = {X[i]: sp.Rational(v) for i, v in enumerate(x)}
    ss = [sp.simplify(fi.subs(sub)) for fi in f]
    J = sp.Matrix([[sp.diff(fi, xj) for xj in X] for fi in f]).subs(sub)
    l = sp.Symbol('l')
    cp = sp.Poly(J.charpoly(l).as_expr(), l)
    c = cp.all_coeffs()                      # high -> low
    while c and c[-1] == 0: c.pop()
    return ss, sp.Poly(c, l), l

def hurwitz_ok(P):
    a = P.all_coeffs()
    if any(ai <= 0 for ai in a): return False, None
    n = len(a) - 1
    dets = []
    for mm in range(1, n + 1):
        H = sp.Matrix(mm, mm, lambda i, j: a[2 * (j + 1) - (i + 1)] if 0 <= 2 * (j + 1) - (i + 1) <= n else 0)
        dets.append(H.det())
    return all(d > 0 for d in dets), dets

for fn in sys.argv[1:]:
    data = json.load(open(fn))
    if isinstance(data, dict): data = [data]
    for item in data:
        w = item['witness'] if 'witness' in item else item
        spx, rx, kk, xx = w['species'], [tuple(r) for r in w['reactions']], w['k'], w['x']
        okpos = all(sp.Rational(v) > 0 for v in kk + xx)
        om = sp.Rational(w['omega'])
        ss, Pext, l = red_charpoly(spx, rx, kk, xx)
        ok1 = all(s == 0 for s in ss)
        ssc, Pc, _ = red_charpoly(spx[:-2], rx[:-2], kk[:-2], xx[:-2])
        okc = all(s == 0 for s in ssc)
        stab, _ = hurwitz_ok(Pc)
        q, rem = sp.div(Pext, sp.Poly(l ** 2 + om ** 2, l))
        okdiv = rem.is_zero
        okg, _ = hurwitz_ok(q)
        simple = q.eval(sp.I * om) != 0
        print(fn, w['X'], 'omega', om, '| all k,x > 0', okpos, '| ext steady', ok1, '| core steady', okc, '| CORE STABLE (Hurwitz)', stab,
              '| (l^2+w^2) divides', okdiv, '| other roots Hurwitz', okg, '| pair simple', simple, '| deg core', Pc.degree(), 'deg ext', Pext.degree())
