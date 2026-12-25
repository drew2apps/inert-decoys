"""D1 test of the root-locus criterion on NINE / NINE_R (+ every dead-end kind). Floats, exploration (computed, one impl).
For sampled base steady states x0 (convex parametrisation: x0 > 0, v0 in the flux cone) we compute p (base char poly),
g = p*G (so r(D*) = p/D* - g), and ask: is there D* in a log grid with n_0 != n_inf (criterion => imaginary pair for
some w)? We record the sub-case 'saddle' (p has exactly one RHP root, p(0) < 0) and the corollary pattern
(n_0 = 2, n_inf = 0). Then we spot-check the predicted crossings by a w-scan of q_w."""
import sys, json, numpy as np, d1lib as L
base = sys.argv[1]; nsamp = int(sys.argv[2]); seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
first = [tuple(sys.argv[4].split('+'))] if len(sys.argv) > 4 else []
net = L.setup(base, first); base = net['name']; rng = np.random.default_rng(seed)
two = base.startswith('NINE')
DEADS = [d for d in (L.nets.TWO_DEAD if two else L.nets.ONE_DEAD) if d not in first]
Dgrid = np.logspace(-4, 8, 49)
stats = {f'{a}+{b}': dict(states=0, saddle=0, crit=0, crit_saddle=0, cor=0, checked=0, confirmed=0, G0pos_saddle=0)
         for a, b in DEADS}
nsad = 0; examples = {}
for it in range(nsamp):
    x, v = L.sample_state(net, rng)
    p = L.charpoly_red(net, L.jac(net, x, v))[0]
    if abs(p[-1]) < 1e-12 * np.abs(p).max():
        continue
    nr = L.n_rhp(p); sad = (nr == 1 and p[-1] < 0)
    nsad += sad
    for a, b in DEADS:
        key = f'{a}+{b}'; st = stats[key]; st['states'] += 1; st['saddle'] += sad
        p_, r1 = L.aug_polys(net, x, v, a, b, 1.0)
        g = p_ - r1
        G0 = g[-1] / p_[-1]  # g = p G, r(0) = p(0)(1/D* - G0)
        if sad and G0 > 0: st['G0pos_saddle'] += 1
        hit = None
        for Ds in Dgrid:
            r = p_ / Ds - g
            n0, ninf = L.counts(p_, r)
            if n0 != ninf:
                hit = (Ds, n0, ninf, r); break
        if hit is None:
            continue
        st['crit'] += 1; st['crit_saddle'] += sad
        if sad and hit[1] == 2 and hit[2] == 0: st['cor'] += 1
        if st['checked'] < 20:
            st['checked'] += 1
            cr = L.hopf_ws(p_, hit[3], np.logspace(-8, 12, 3000) * (1.0 / abs(hit[3][-1] / p_[-1])))
            ok = (len(cr) > 0 and cr[0][2] == hit[1] and cr[-1][3] == hit[2]
                  and all(abs(c[4].imag) > 0 and (c[2] - c[3]) % 2 == 0 for c in cr))
            st['confirmed'] += ok
            if ok and key not in examples:
                examples[key] = dict(x=x.tolist(), v=v.tolist(), Dstar=hit[0], n0=hit[1], ninf=hit[2],
                                     crossing=[(c[0], c[1], c[2], c[3], [c[4].real, c[4].imag]) for c in cr])
print(base, 'samples', nsamp, 'saddles', nsad)
for k, st in stats.items():
    print(f"{k:8s} crit {st['crit']:6d} (saddle {st['crit_saddle']:5d}, corollary 2->0 {st['cor']:5d}); "
          f"saddles with G0>0 {st['G0pos_saddle']:5d}; w-scan confirmed {st['confirmed']}/{st['checked']}")
json.dump(dict(base=base, nsamp=nsamp, seed=seed, nsad=nsad, stats=stats, examples=examples),
          open(f'd1_scan_{base}_{seed}.json', 'w'), indent=1, default=float)
