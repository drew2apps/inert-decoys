"""Exact sign facts behind the low-frequency remark in the classification (Sec. 4, remark after Thm. 4.11), in the
classification's convex coordinates: h = 1/x, cycle fluxes c0 (through ME, MpF), c1 (through MpE, MppF) and, for DFC_R,
the unbinding fluxes c2, c3, c4, c5 of ME, MpE, MppF, MpF. J = N diag(v) Y^T diag(h); p = lam^6 + a1 lam^5 + ... + a6;
r = p at h_X = 0, r0 = r6, r1 = r5. Checks, for DFC and DFC_R:
  X = Mp:        r1 has only positive coefficients;
  X = E:         (h_M + h_ME)(c0 + c2) r1 - r0 has no negative coefficient and is nonzero (so r0 = 0 implies r1 > 0);
  X = F:         (h_Mpp + h_MppF)(c1 + c4) r1 - r0 likewise (mirror image of E);
  X = MpE, MpF:  r0 has only positive coefficients (so r0 > 0; classification Cor. 3.1).
These are the clamped-fold certificates of the repository file clamp_certs.json (there in other variable names) for
the targets used. Independent of the repository code. Run: python3 -I check_lowhigh_remark.py"""
import resource, sympy as sp
SP = ['M', 'Mp', 'Mpp', 'E', 'F', 'ME', 'MpE', 'MppF', 'MpF']
RX = [(['M', 'E'], ['ME']), (['ME'], ['Mp', 'E']), (['Mp', 'E'], ['MpE']), (['MpE'], ['Mpp', 'E']),
      (['Mpp', 'F'], ['MppF']), (['MppF'], ['Mp', 'F']), (['Mp', 'F'], ['MpF']), (['MpF'], ['M', 'F'])]
REV = [(['ME'], ['M', 'E']), (['MpE'], ['Mp', 'E']), (['MppF'], ['Mpp', 'F']), (['MpF'], ['Mp', 'F'])]
H = dict(zip(SP, sp.symbols(['h' + s for s in SP], positive=True)))
c = sp.symbols('c0:6', positive=True)
lam = sp.Symbol('lam')
def coeffs(rev):
    rx = RX + (REV if rev else [])
    # cycle c0: reactions 0,1,6,7; cycle c1: 2,3,4,5; futile pairs (binding j, unbinding 8+i) with fluxes c2..c5
    v = [c[0], c[0], c[1], c[1], c[1], c[1], c[0], c[0]]
    if rev:
        for i, j in enumerate([0, 2, 4, 6]): v[j] += c[2 + i]
        v += [c[2], c[3], c[4], c[5]]
    n, m = len(SP), len(rx); N = sp.zeros(n, m); Y = sp.zeros(n, m)
    for j, (re, pr) in enumerate(rx):
        for s in re: N[SP.index(s), j] -= 1; Y[SP.index(s), j] += 1
        for s in pr: N[SP.index(s), j] += 1
    assert N * sp.Matrix(v) == sp.zeros(n, 1)
    a = (N * sp.diag(*v) * Y.T * sp.diag(*[H[s] for s in SP])).charpoly(lam).all_coeffs()
    assert all(sp.expand(t) == 0 for t in a[7:])
    return [sp.expand(t) for t in a[:7]]
def nonneg(e, gens):
    P = sp.Poly(e, *gens); co = P.coeffs()
    return (not P.is_zero) and all(t > 0 for t in co), len(co)
ok = True
for rev in (False, True):
    net = 'DFC_R' if rev else 'DFC'; a = coeffs(rev); gens = list(H.values()) + list(c if rev else c[:2])
    r = lambda X, k: a[k].subs(H[X], 0)
    tests = {'Mp: r1 > 0 coefficientwise': r('Mp', 5),
             'E: (hM+hME)(c0+c2) r1 - r0': (H['M'] + H['ME']) * (c[0] + (c[2] if rev else 0)) * r('E', 5) - r('E', 6),
             'F: (hMpp+hMppF)(c1+c4) r1 - r0': (H['Mpp'] + H['MppF']) * (c[1] + (c[4] if rev else 0)) * r('F', 5) - r('F', 6),
             'MpE: r0 > 0 coefficientwise': r('MpE', 6), 'MpF: r0 > 0 coefficientwise': r('MpF', 6)}
    for name, e in tests.items():
        good, nt = nonneg(sp.expand(e), gens); ok &= good
        print(f'{net:5s} {name:34s} terms {nt:6d}  {"OK" if good else "FAIL"}', flush=True)
print('peak RSS MB', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // 1024)
print('LOWHIGH OK' if ok else 'LOWHIGH FAIL'); raise SystemExit(0 if ok else 1)
