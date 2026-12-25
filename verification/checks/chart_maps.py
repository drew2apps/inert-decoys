"""The charts themselves, not only their images: every intermediate denominator is positive on the chart domain, the
composite map lands in the region, it is injective, and it is onto the region.

Charts:
  A   region chart of R0 = {E = -D6 > 0, r6 > 0} (DFC, decoy on M), case hMppF >= hF (lib/regchart.caseA and
      certs/charts/y_fold_chart_A.spec.json): hMpE = hME hMppF s/hMpF; s = (g0 + sig)/g1; hE = (nu + v)/kap; hMppF = hF + u
  B   the same for hMppF < hF (caseB, y_fold_chart_B.spec.json): hMpE = hME hMppF s/hMpF;
      s = (g0 (hE+hME) u + g1 (hE hF + 2 hE hMpF) sig)/(g1 (hE+hME) u (1+sig)); hE = (hME (u+hMppF+hMpF) + v)/hMpF; hF = hMppF + u
  R6  chart of {r6 > 0} (decoy on M) used for Delta5(r) (delta5_r_chart.spec.json): hMppF = (A0 + w)/C1
  ME  chart of {r6 > 0} for the decoy on ME (Thm. 33a): hMpp = (hE hM + tau)/g, hMppF = (g K + z)/(g hMp tau), g = hE + hM
  P2, P1a, P1b  charts of {D6 > 0} (Prop. D6pos, Table D6charts): the identities that make them bijections.
The variables of a chart range over (0, oo), except u of chart A over [0, oo) (boundary hMppF = hF).

Checked exactly (flint coefficientwise, sympy rational identities):
  (den)  each step's denominator, carried through the later steps (times the later denominators to their degrees), is a
         nonzero polynomial with no negative coefficient, nonzero at u = 0 for chart A: every denominator is > 0;
  (into) E and r6 carried through the whole chain have no negative coefficient and are nonzero (and the case
         inequality becomes u): the composite map sends the chart domain into the region;
  (inv)  psi(phi(t)) = t and phi(psi(h)) = h for an explicit inverse psi (rational identities): phi is injective;
  (onto) the identities that make psi positive on the region:
         A, B: E hMpF = c0^3 c1^3 hME hMppF (s g1 - g0) and r6 = c0^3 c1^3 hMp hMpp hME hMppF (hE hF + 2 hE hMpF
               + s (hE+hME)(hMppF - hF)) at hMpE = hME hMppF s/hMpF; g1 = hE kap - nu; g0, kap > 0 coefficientwise;
               nu > 0 coefficientwise after hMppF = hF + u;  B: at hF = hMppF + u,
               (hE hF + 2 hE hMpF) g1 - g0 (hE+hME) u = (hE hMpF - hME (u + hMppF + hMpF)) Phi11, Phi11 > 0 coefficientwise.
               Argument: on R0, E > 0 and s, g0 > 0 force g1 > 0 and s > g0/g1 (so v = g1 > 0 and sig > 0 in A); in B,
               r6 > 0 gives s < U = (hE hF + 2 hE hMpF)/((hE+hME) u), so U > L = g0/g1, hence v > 0 and sig > 0.
         R6: r6(hMppF = (A0+w)/C1) = c0^3 c1^3 hMp hMpp w and C1 > 0, so w = C1 hMppF - A0 > 0 exactly on {r6 > 0}.
         ME: g r6(chart) = c0^3 c1^3 hMpE hMpF z, and r6 > 0 forces tau > 0 (r6 = -c0^3 c1^3 hMpE hMpF B with
             B = K - hMp hMppF tau); inverse tau = g hMpp - hE hM, z = g hMp tau hMppF - g K.
         P2, P1a, P1b: D6/(c0^3 c1^3) = sigma + hME rho, sigma = hMpE hMpF e, rho > 0 coefficientwise; P2 gives e = w;
             P1b gives e = -K2 rho'/(1 + rho'); P1a: -e and rho > 0 coefficientwise after hE = hMpp + varsigma.
Randomised (exact rationals): N chart points per region chart map into R0 and the case, and psi maps them back;
20 N random positive states: psi(h) has positive coordinates exactly when h is in R0, and then phi(psi(h)) = h.
Planted controls (each must FAIL): --plant den (chart A s-denominator g1 replaced by g1 - hME hMppF hMpF),
  --plant into (chart A s-numerator g0 - sig), --plant inv (inverse v = hE kap - nu + 1).
usage: python3 -I chart_maps.py [--plant den|into|inv] [--n N]
"""
import sys, os, json, random
from fractions import Fraction as Fr
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
import sympy as sp
from lib import builder, regchart as RC, runinfo as RI

plant = sys.argv[sys.argv.index('--plant') + 1] if '--plant' in sys.argv else None
NPTS = int(sys.argv[sys.argv.index('--n') + 1]) if '--n' in sys.argv else 200
ok = True


def check(name, cond, **kw):
    global ok
    ok = ok and bool(cond)
    RI.log(('PASS ' if cond else 'FAIL ') + name + (' ' + json.dumps(kw, default=str) if kw else ''))


def nneg(p):
    return sum(1 for c in p.coeffs() if c < 0)


SY = {n: sp.Symbol(n) for n in RC.NEW + ['w', 'tau', 'z', 'hM', 'varsigma', 'rho_']}


def to_sympy(p, names):
    out = 0
    for e, c in p.to_dict().items():
        t = sp.Integer(int(c))
        for n, k in zip(names, e):
            if k:
                t *= SY[n] ** int(k)
        out += t
    return out


def sxp(p):
    return to_sympy(p, RC.NEW)


def spec(name):
    return json.load(open(os.path.join(ROOT, 'certs', 'charts', name + '.spec.json')))


steps = {
    'A': [('hMpE', RC.m * RC.y * RC.s, RC.z), ('s', RC.g0 + RC.t, RC.g1), ('hE', RC.nu + RC.v, RC.kap), ('hMppF', RC.f + RC.u, RC.ONE)],
    'B': [('hMpE', RC.m * RC.y * RC.s, RC.z),
          ('s', RC.g0 * (RC.e + RC.m) * RC.u + RC.g1 * (RC.e * RC.f + 2 * RC.e * RC.z) * RC.t, RC.g1 * (RC.e + RC.m) * RC.u * (1 + RC.t)),
          ('hE', RC.m * (RC.u + RC.y + RC.z) + RC.v, RC.z), ('hF', RC.y + RC.u, RC.ONE)]}
loc = {k: SY[k] for k in SY}
for case, fn in (('A', 'y_fold_chart_A'), ('B', 'y_fold_chart_B')):
    sc = spec(fn)['chain']
    same = len(sc) == 4
    for (var, num, den), st in zip(steps[case], sc):
        same = same and var == st['var'] and sp.expand(sxp(num) - sp.sympify(st['num'], locals=loc)) == 0 \
            and sp.expand(sxp(den) - sp.sympify(st['den'], locals=loc)) == 0
    check('chart %s: certs/charts/%s.spec.json is the chart of lib/regchart' % (case, fn), same)
if plant == 'den':
    steps['A'][1] = ('s', RC.g0 + RC.t, RC.g1 - RC.m * RC.y * RC.z)
if plant == 'into':
    steps['A'][1] = ('s', RC.g0 - RC.t, RC.g1)

ctx0, names0, r0, D0 = builder.build('DFC')
assert names0 == RC.NAMES
E = RC.lift(-D0[6]); R6 = RC.lift(r0[6])


def carry(p, st, start):
    for var, num, den in st[start:]:
        p, _ = RC.subst(p, var, num, den)
    return p


def positive_poly(name, p, zero_var=None):
    good = (not p.is_zero()) and nneg(p) == 0
    if good and zero_var:
        good = not p.subs({zero_var: 0}).is_zero()
    check(name, good, terms=len(p), negative=nneg(p))


for case in ('A', 'B'):
    st = steps[case]
    for i, (var, num, den) in enumerate(st):
        if den != RC.ONE:
            positive_poly('chart %s step %d (%s): denominator > 0 on the chart domain' % (case, i + 1, var),
                          carry(den, st, i + 1), 'u' if case == 'A' else None)
    for nm, p in (('E = -D6', E), ('r6', R6)):
        positive_poly('chart %s: %s through the chart has no negative coefficient (lands in R0)' % (case, nm),
                      carry(p, st, 0), 'u' if case == 'A' else None)
    lhs = (RC.y - RC.f) if case == 'A' else (RC.f - RC.y)
    check('chart %s: the case inequality through the chart equals u' % case, carry(lhs, st, 0) == RC.u)

# ---------------------------------------------------------------- identities for "onto"
S = SY
e, f, m, q, y, z, P, Q, s, u, v, t = [S[n] for n in ('hE', 'hF', 'hME', 'hMpE', 'hMppF', 'hMpF', 'hMp', 'hMpp', 's', 'u', 'v', 'sig')]
c0, c1 = S['c0'], S['c1']
K3 = c0 ** 3 * c1 ** 3
g0s, g1s, kaps, nus, Es, R6s = sxp(RC.g0), sxp(RC.g1), sxp(RC.kap), sxp(RC.nu), sxp(E), sxp(R6)
qs = m * y * s / z
check('identity: E hMpF = c0^3 c1^3 hME hMppF (s g1 - g0) at hMpE = hME hMppF s/hMpF',
      sp.expand(sp.together(Es.subs(q, qs) * z - K3 * m * y * (s * g1s - g0s)).as_numer_denom()[0]) == 0)
check('identity: r6 = c0^3 c1^3 hMp hMpp hME hMppF (hE hF + 2 hE hMpF + s (hE+hME)(hMppF - hF)) at hMpE = hME hMppF s/hMpF',
      sp.expand(sp.together(R6s.subs(q, qs) - K3 * P * Q * m * y * (e * f + 2 * e * z + s * (e + m) * (y - f))).as_numer_denom()[0]) == 0)
check('identity: g1 = hE kap - nu', sp.expand(g1s - (e * kaps - nus)) == 0)
positive_poly('g0 has positive coefficients', RC.g0)
positive_poly('kap has positive coefficients', RC.kap)
positive_poly('nu at hMppF = hF + u has positive coefficients', RC.subst(RC.nu, 'hMppF', RC.f + RC.u, RC.ONE)[0])
lhsB = sp.expand(((e * f + 2 * e * z) * g1s - g0s * (e + m) * u).subs(f, y + u))
gens = sorted(lhsB.free_symbols, key=str)
quo, rem = sp.div(sp.Poly(lhsB, *gens), sp.Poly(e * z - m * (u + y + z), *gens))
check('identity: (hE hF + 2 hE hMpF) g1 - g0 (hE+hME) u = (hE hMpF - hME (u+hMppF+hMpF)) Phi11 at hF = hMppF + u',
      rem.is_zero, Phi11_terms=len(quo.terms()))
check('Phi11 has positive coefficients', all(c > 0 for c in quo.coeffs()))


def phi_sym(case):
    """forward map chart variables -> eliminated h (sympy); the chain applies steps in order, so compose backwards."""
    img = {}
    for var, num, den in reversed(steps[case]):
        val = (sxp(num) / sxp(den)).subs(img, simultaneous=True)
        img[S[var]] = val
    img.pop(S['s'])          # s is an intermediate variable of the chain, not a coordinate
    return img


def psi_sym(case):
    sq = q * z / (m * y)
    if case == 'A':
        out = {S['u']: y - f, S['v']: e * kaps - nus, S['sig']: sq * g1s - g0s}
        if plant == 'inv':
            out[S['v']] = out[S['v']] + 1
    else:
        L, U = g0s / g1s, (e * f + 2 * e * z) / ((e + m) * (f - y))
        out = {S['u']: f - y, S['v']: e * z - m * ((f - y) + y + z), S['sig']: (sq - L) / (U - sq)}
    return out


for case in ('A', 'B'):
    ph, ps = phi_sym(case), psi_sym(case)
    good = all(sp.cancel(sp.together(ps[var].subs(ph, simultaneous=True)) - var) == 0 for var in (S['u'], S['v'], S['sig']))
    check('chart %s: psi(phi(t)) = t (rational identity): phi is injective' % case, good)
    good = all(sp.cancel(sp.together(ph[k].subs(ps, simultaneous=True)) - k) == 0 for k in ph)
    check('chart %s: phi(psi(h)) = h (rational identity)' % case, good)

# R6 chart
A0 = f * q * z * (e + m); C1 = e * f * m + 2 * e * m * z + e * q * z + m * q * z; w = S['w']
sc = spec('delta5_r_chart')['chain'][0]
check('R6 chart: the spec is hMppF = (A0 + w)/C1',
      sp.expand(sp.sympify(sc['num'], locals=loc) - (A0 + w)) == 0 and sp.expand(sp.sympify(sc['den'], locals=loc) - C1) == 0)
check('R6 chart: r6(hMppF = (A0 + w)/C1) = c0^3 c1^3 hMp hMpp w, and C1 has positive coefficients',
      sp.cancel(R6s.subs(y, (A0 + w) / C1) - K3 * P * Q * w) == 0 and all(cc > 0 for cc in sp.Poly(C1, e, f, m, q, z).coeffs()))
check('R6 chart: inverse w = C1 hMppF - A0', sp.cancel((C1 * y - A0).subs(y, (A0 + w) / C1) - w) == 0)

# ME chart (Thm 33a)
ctxME, namesME, rME, DME = builder.build('DFC', X='ME')
hM, tau, zz = S['hM'], S['tau'], S['z']
r6ME = to_sympy(rME[6], namesME)
g = e + hM
Kb = e * f * hM * P + Q * (e * f * hM + e * f * P + e * hM * P + f * hM * P)
Bb = Kb - P * y * (Q * (e + hM) - e * hM)
check('ME chart: r6 = -c0^3 c1^3 hMpE hMpF (K - hMp hMppF (hMpp (hE + hM) - hE hM))', sp.expand(r6ME + K3 * q * z * Bb) == 0)
mpp = (e * hM + tau) / g
gK = sp.cancel(g * Kb.subs(Q, mpp))
mppf = (gK + zz) / (g * P * tau)
check('ME chart: g K(hMpp = (hE hM + tau)/g) is a polynomial with positive coefficients',
      sp.fraction(sp.together(gK))[1] == 1 and all(cc > 0 for cc in sp.Poly(sp.expand(gK), *sorted(gK.free_symbols, key=str)).coeffs()))
check('ME chart: g r6(chart) = c0^3 c1^3 hMpE hMpF z', sp.cancel(g * r6ME.subs({Q: mpp, y: mppf}, simultaneous=True) - K3 * q * z * zz) == 0)
check('ME chart: B = K - hMp hMppF tau at hMpp = (hE hM + tau)/g (so r6 > 0, i.e. B < 0, forces tau > 0)',
      sp.cancel(Bb.subs(Q, mpp) - (Kb.subs(Q, mpp) - P * y * tau)) == 0)
it, iz = g * Q - e * hM, g * P * (g * Q - e * hM) * y - g * Kb
check('ME chart: inverse tau = g hMpp - hE hM, z = g hMp tau hMppF - g K',
      sp.cancel(it.subs({Q: mpp, y: mppf}, simultaneous=True) - tau) == 0 and sp.cancel(iz.subs({Q: mpp, y: mppf}, simultaneous=True) - zz) == 0)

# D6 > 0 charts (Table D6charts)
D6s = sxp(RC.lift(D0[6]))
Dt = sp.expand(D6s / K3)
rho = sp.expand(sp.diff(Dt, m)); sigma = sp.expand(Dt - m * rho)
K2 = e * f * P + e * f * Q + e * P * Q + f * P * Q
ee = P * y * (Q - e) - K2
vs, rr = S['varsigma'], S['rho_']
check('D6 = c0^3 c1^3 (sigma + hME rho), rho free of hME, sigma = hMpE hMpF e', sp.expand(sp.diff(rho, m)) == 0 and sp.expand(sigma - q * z * ee) == 0)
check('rho has positive coefficients', all(cc > 0 for cc in sp.Poly(rho, *sorted(rho.free_symbols, key=str)).coeffs()))
K2t = K2.subs(Q, e + S['tau'])
check('P2: e(hMpp = hE + tau, hMppF = (K2 + w)/(hMp tau)) = w', sp.cancel(ee.subs(Q, e + S['tau']).subs(y, (K2t + w) / (P * S['tau'])) - w) == 0)
check('P1b: e(hMpp = hE + tau, hMppF = K2/(hMp tau (1 + rho\'))) = -K2 rho\'/(1 + rho\')',
      sp.cancel(ee.subs(Q, e + S['tau']).subs(y, K2t / (P * S['tau'] * (1 + rr))) + K2t * rr / (1 + rr)) == 0)
p1a = sp.expand(-ee.subs(e, Q + vs))
check('P1a: -e(hE = hMpp + varsigma) and rho(hE = hMpp + varsigma) have positive coefficients',
      all(cc > 0 for cc in sp.Poly(p1a, *sorted(p1a.free_symbols, key=str)).coeffs()) and
      all(cc > 0 for cc in sp.Poly(sp.expand(rho.subs(e, Q + vs)), *sorted(rho.subs(e, Q + vs).free_symbols, key=str)).coeffs()))

# the substitutions used by the D6 > 0 recipe (recipes/d6pos/charts.py, which d6pos.py runs) are the ones checked above
sys.path.insert(0, os.path.join(ROOT, 'recipes', 'd6pos'))
import charts as D6R
CHR, vR, zR = D6R.charts()
tr = {vR[n]: S[n] for n in ('hE', 'hF', 'hMp', 'hMpp', 'hME', 'hMpE', 'hMppF', 'hMpF')}
tr.update({sp.Symbol('tau'): S['tau'], sp.Symbol('w'): S['w'], sp.Symbol('sig'): vs, sp.Symbol('rho'): rr})
mine = {'P2': {Q: e + S['tau'], y: (K2t + S['w']) / (P * S['tau'])}, 'P1a': {e: Q + vs},
        'P1b': {Q: e + S['tau'], y: K2t / (P * S['tau'] * (1 + rr))}}
same = set(CHR) == set(mine)
for nm, (sub, _) in CHR.items():
    sr = {tr[k_]: sp.sympify(v_).xreplace(tr) for k_, v_ in sub.items()}
    same &= set(sr) == set(mine[nm]) and all(sp.cancel(sr[k_] - mine[nm][k_]) == 0 for k_ in sr)
check('D6 > 0 charts: the substitutions of recipes/d6pos/charts.py (P2, P1a, P1b) equal the ones checked here', same)
check('D6 > 0 charts P1a, P1b: hME = (z - sigma)/rho gives D6/(c0^3 c1^3) = z (so z > 0 is exactly D6 > 0)',
      sp.cancel((sigma + m * rho).subs(m, (zz - sigma) / rho) - zz) == 0)

# ---------------------------------------------------------------- randomised exact checks (region charts)
rng = random.Random(20261223)
def rnd(): return Fr(rng.randint(1, 2 ** 12), rng.randint(1, 2 ** 12)) * Fr(2) ** rng.randint(-10, 10)
lamE = sp.lambdify([S[n] for n in RC.NAMES], Es, modules=[{}])
lamR = sp.lambdify([S[n] for n in RC.NAMES], R6s, modules=[{}])
fwd = {c: {str(k): sp.lambdify([S[n] for n in RC.NEW], vv, modules=[{}]) for k, vv in phi_sym(c).items()} for c in ('A', 'B')}
inv = {c: {str(k): sp.lambdify([S[n] for n in RC.NAMES], vv, modules=[{}]) for k, vv in psi_sym(c).items()} for c in ('A', 'B')}
bad_into = bad_back = 0
for c in ('A', 'B'):
    for i in range(NPTS):
        pt = {n: rnd() for n in RC.NEW if n != 's'}
        if c == 'A' and i % 10 == 0:
            pt['u'] = Fr(0)
        hval = dict(pt)
        hval.update({k: fn(*[pt.get(n, 0) for n in RC.NEW]) for k, fn in fwd[c].items()})
        hv = [hval[n] for n in RC.NAMES]
        inR = all(x > 0 for x in hv) and lamE(*hv) > 0 and lamR(*hv) > 0 and ((hval['hMppF'] >= hval['hF']) if c == 'A' else (hval['hMppF'] < hval['hF']))
        bad_into += not inR
        try:
            back = {k: fn(*hv) for k, fn in inv[c].items()}
            bad_back += any(back[n] != pt[n] for n in ('u', 'v', 'sig'))
        except ZeroDivisionError:
            bad_back += 1
check('random chart points (%d per case): image in R0 and in the case' % NPTS, bad_into == 0, failures=bad_into)
check('random chart points: psi maps the image back to the chart point', bad_back == 0, failures=bad_back)
nin = {'A': 0, 'B': 0}; mism = 0; ntot = 0
while ntot < 20 * NPTS:
    ntot += 1
    hv = [rnd() for _ in RC.NAMES]
    hd = dict(zip(RC.NAMES, hv))
    inR = lamE(*hv) > 0 and lamR(*hv) > 0
    c = 'A' if hd['hMppF'] >= hd['hF'] else 'B'
    try:
        back = {k: fn(*hv) for k, fn in inv[c].items()}
        pos = all(back[n] > 0 for n in ('v', 'sig')) and back['u'] >= 0
    except ZeroDivisionError:
        pos = False
    mism += pos != inR
    if inR and pos:
        nin[c] += 1
        pt = {n: hd[n] for n in RC.NAMES}; pt.update(back)
        again = {k: fn(*[pt.get(n, 0) for n in RC.NEW]) for k, fn in fwd[c].items()}
        mism += any(again[k] != hd[k] for k in again)
check('random positive states (%d): psi(h) > 0 exactly on R0 (%d in case A, %d in case B), and phi(psi(h)) = h' % (ntot, nin['A'], nin['B']),
      mism == 0 and min(nin.values()) > 0, mismatches=mism)
RI.finish(ok, plant=plant, points=NPTS, states=ntot, in_R0=nin)
