"""
computed one implementation, exploration.)

Base: NINE_R (distributive, ordered: M = ERK2, Mp = ERK2-pY (MEK's first product) / ERK2-pT (MKP3's first product),
Mpp = ERK2-pTpY; E = MEK1, F = MKP3). Michaelis constants and kcat from Markevich, Hoek, Kholodenko 2004 (J Cell Biol
164:353, Fig. 3 legend, values in nM and 1/s):
 kinase site 1: Km1 = 50, kcat1 = 0.01; site 2: Km2 = 500, kcat2 = 15
 phosphatase Mpp->Mp: Km3 = 22, kcat3 = 0.084; Mp->M: Km4 = 18, kcat4 = 0.06
(kcat3/Km3 = 3.8e-3 /nM/s matches Zhou & Zhang 2001, JBC 276:32382, kcat/Km 3.8e6 /M/s.) Binding on-rates are not
given there: kon_i = kappa * max_i(kcat_i/Km_i) scanned (kappa >= 1 keeps every off-rate >= 0).
Variants:
 MF : dead end M + F <-> D (MKP3 bound to unphosphorylated ERK2, non-productive), Kd and kon scanned
 TRAP : substrate-trapping mutant F' (new species): Mpp + F' <-> D' only
 TRAPK: KIM-type trap F' binding M, Mp and Mpp with the same Kd (three dead-end complexes)
Steady states are parametrised exactly by free (M, E, F[, F']): every complex and Mp, Mpp follow from the step balances
(explicit formulas below), so a log grid in these free concentrations covers all positive steady states. A Hopf point
in total-concentration space is flagged where #RHP eigenvalues on the class changes by 2 between grid neighbours with a
complex critical pair; then refined by bisection on that grid edge (H_{s-1} sign change)."""
import sys, json, itertools, numpy as np
Km1, kc1, Km2, kc2, Km3, kc3, Km4, kc4 = 50., 0.01, 500., 15., 22., 0.084, 18., 0.06
SP = ['M', 'Mp', 'Mpp', 'E', 'F', 'ME', 'MpE', 'MppF', 'MpF', 'D1', 'D2', 'D3', 'Fp']
IDX = {s: i for i, s in enumerate(SP)}
def reactions(variant, kon, konD, Kd):
    k1on = k3on = k5on = k7on = kon
    R = [({'M': 1, 'E': 1}, {'ME': 1}, k1on), ({'ME': 1}, {'M': 1, 'E': 1}, kon * Km1 - kc1), ({'ME': 1}, {'Mp': 1, 'E': 1}, kc1),
         ({'Mp': 1, 'E': 1}, {'MpE': 1}, k3on), ({'MpE': 1}, {'Mp': 1, 'E': 1}, kon * Km2 - kc2), ({'MpE': 1}, {'Mpp': 1, 'E': 1}, kc2),
         ({'Mpp': 1, 'F': 1}, {'MppF': 1}, k5on), ({'MppF': 1}, {'Mpp': 1, 'F': 1}, kon * Km3 - kc3), ({'MppF': 1}, {'Mp': 1, 'F': 1}, kc3),
         ({'Mp': 1, 'F': 1}, {'MpF': 1}, k7on), ({'MpF': 1}, {'Mp': 1, 'F': 1}, kon * Km4 - kc4), ({'MpF': 1}, {'M': 1, 'F': 1}, kc4)]
    if variant == 'MF':
        R += [({'M': 1, 'F': 1}, {'D1': 1}, konD), ({'D1': 1}, {'M': 1, 'F': 1}, konD * Kd)]
    elif variant == 'TRAP':
        R += [({'Mpp': 1, 'Fp': 1}, {'D3': 1}, konD), ({'D3': 1}, {'Mpp': 1, 'Fp': 1}, konD * Kd)]
    elif variant == 'TRAPK':
        for s_, d_ in (('M', 'D1'), ('Mp', 'D2'), ('Mpp', 'D3')):
            R += [({s_: 1, 'Fp': 1}, {d_: 1}, konD), ({d_: 1}, {s_: 1, 'Fp': 1}, konD * Kd)]
    return R
def species_used(variant):
    base = SP[:9]
    return base + {'NONE': [], 'MF': ['D1'], 'TRAP': ['D3', 'Fp'], 'TRAPK': ['D1', 'D2', 'D3', 'Fp']}[variant]
def build(variant, kon, konD, Kd):
    sp_ = species_used(variant); ix = {s: i for i, s in enumerate(sp_)}
    R = reactions(variant, kon, konD, Kd) if variant != 'NONE' else reactions('MF', kon, konD, Kd)[:12]
    n, r = len(sp_), len(R)
    Y = np.zeros((n, r)); N = np.zeros((n, r)); k = np.zeros(r)
    for j, (a, b, kk) in enumerate(R):
        for s_, e in a.items(): Y[ix[s_], j] += e; N[ix[s_], j] -= e
        for s_, e in b.items(): N[ix[s_], j] += e
        k[j] = kk
    U, S, _ = np.linalg.svd(N); s = int((S > 1e-9 * S.max()).sum())
    return dict(sp=sp_, ix=ix, Y=Y, N=N, k=k, s=s, B=U[:, :s], variant=variant, Kd=Kd)
def steady(net, M, E, F, Fp=None):
    """exact steady state from free M, E, F (and F')."""
    Mp = (kc1 * Km4 / (kc4 * Km1)) * M * E / F
    Mpp = (kc2 * Km3 / (kc3 * Km2)) * Mp * E / F
    x = dict(M=M, Mp=Mp, Mpp=Mpp, E=E, F=F, ME=M * E / Km1, MpE=Mp * E / Km2, MppF=Mpp * F / Km3, MpF=Mp * F / Km4)
    v = net['variant']; Kd = net['Kd']
    if v == 'MF': x['D1'] = M * F / Kd
    if v == 'TRAP': x['Fp'] = Fp; x['D3'] = Mpp * Fp / Kd
    if v == 'TRAPK': x['Fp'] = Fp; x['D1'] = M * Fp / Kd; x['D2'] = Mp * Fp / Kd; x['D3'] = Mpp * Fp / Kd
    return np.array([x[s] for s in net['sp']])
def rates(net, x):
    return net['k'] * np.prod(x[:, None] ** net['Y'], axis=0)
def spec(net, x):
    v = rates(net, x)
    J = net['N'] @ np.diag(v) @ net['Y'].T @ np.diag(1 / x)
    ev = np.linalg.eigvals(net['B'].T @ J @ net['B'])
    return ev, np.abs(net['N'] @ v).max() / v.max()
def totals(net, x):
    ix = net['ix']; g = lambda s: x[ix[s]] if s in ix else 0.
    Mt = sum(g(s) for s in ['M', 'Mp', 'Mpp', 'ME', 'MpE', 'MppF', 'MpF', 'D1', 'D2', 'D3'])
    Et = g('E') + g('ME') + g('MpE'); Ft = g('F') + g('MppF') + g('MpF') + (g('D1') if net['variant'] == 'MF' else 0)
    Fpt = g('Fp') + (g('D1') + g('D2') + g('D3') if net['variant'] == 'TRAPK' else g('D3'))
    return dict(ERK=Mt, MEK=Et, MKP3=Ft, trap=Fpt)
def scan(net, grid, gridp=None):
    """returns Hopf-candidate edges."""
    axes = [grid, grid, grid] + ([gridp] if gridp is not None else [])
    shape = tuple(len(a) for a in axes)
    nr = np.zeros(shape, int); crit = {}
    for idx in itertools.product(*[range(m) for m in shape]):
        args = [axes[d][idx[d]] for d in range(len(shape))]
        x = steady(net, *args)
        ev, res = spec(net, x)
        nr[idx] = int((ev.real > 0).sum())
        crit[idx] = ev[np.argmin(np.abs(ev.real))]
    hits = []
    for idx in itertools.product(*[range(m) for m in shape]):
        for d in range(len(shape)):
            j = list(idx); j[d] += 1; j = tuple(j)
            if j[d] >= shape[d]: continue
            if abs(nr[idx] - nr[j]) == 2 and min(nr[idx], nr[j]) == 0:
                hits.append((idx, j))
    return nr, hits, axes
def refine(net, axes, a, b, it=60):
    pa = np.array([axes[d][a[d]] for d in range(len(a))]); pb = np.array([axes[d][b[d]] for d in range(len(b))])
    la, lb = np.log(pa), np.log(pb)
    fa = int((spec(net, steady(net, *np.exp(la)))[0].real > 0).sum())
    for _ in range(it):
        m = (la + lb) / 2; fm = int((spec(net, steady(net, *np.exp(m)))[0].real > 0).sum())
        if fm == fa: la = m
        else: lb = m
    x = steady(net, *np.exp((la + lb) / 2)); ev, res = spec(net, x)
    e = ev[np.argmin(np.abs(ev.real))]
    return x, e, res
if __name__ == '__main__':
    variant = sys.argv[1]; out = []
    grid = np.logspace(-2, 4, int(sys.argv[2]) if len(sys.argv) > 2 else 22)   # nM, free concentrations
    gridp = np.logspace(-1, 4, 10) if variant.startswith('TRAP') else None
    kmin = max(kc1 / Km1, kc2 / Km2, kc3 / Km3, kc4 / Km4)
    Kds = [1., 10., 100., 1000., 10000.] if variant != 'NONE' else [1.]
    konDs = [1e-4, 1e-3, 1e-2, 1e-1] if variant != 'NONE' else [1.]
    for kappa, Kd, konD in itertools.product([1.5, 10., 30.], Kds, konDs):
        kon = kappa * kmin
        net = build(variant, kon, konD, Kd)
        nr, hits, axes = scan(net, grid, gridp)
        rec = dict(kappa=kappa, kon=kon, Kd=Kd, konD=konD, n_states=int(nr.size), n_bistable_like=int((nr % 2 == 1).sum()),
                   n_two_rhp=int((nr == 2).sum()), hopf_edges=len(hits))
        if hits:
            pts = []
            for a, b in hits[:6]:
                x, e, res = refine(net, axes, a, b)
                if abs(e.imag) > 1e-9 and abs(e.real) < 1e-6 * abs(e.imag) + 1e-12:
                    pts.append(dict(free=[float(t) for t in x[:5]], totals=totals(net, x), omega=float(abs(e.imag)),
                                    period_s=float(2 * np.pi / abs(e.imag)), re=float(e.real), resid=float(res)))
            rec['hopf_points'] = pts
        out.append(rec)
        print(json.dumps({k: v for k, v in rec.items() if k != 'hopf_points'}),
              ('first Hopf: ' + json.dumps(rec['hopf_points'][0]) if rec.get('hopf_points') else ''), flush=True)
    json.dump(out, open(f'd2_{variant}.json', 'w'), indent=1)
