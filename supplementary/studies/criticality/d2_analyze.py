"""Summaries for d2_sample.py output (fold proximity and count typicality, published vs null) and d2_local.py output.
usage: python3 -I d2_analyze.py multi.json [local.json]"""
import json, sys, random, statistics as st

def prox(o, s):
    c0 = o['count']; L = o['pert'][s]
    ok = [c for c in L if c[0] == 'ok' and not c[3]]
    if c0[0] != 'ok' or c0[3] or not ok: return None, None
    pp = sum(1 for c in ok if c[2] != c0[2]) / len(ok)
    pr = sum(1 for c in ok if c[1] != c0[1] and c[2] != c0[2]) / len(ok)   # n_pos and n_real both change
    return pp, pr

def midrank(v, others):
    return (sum(1 for o in others if o < v) + 0.5 * sum(1 for o in others if o == v)) / len(others)

def main():
    R = json.load(open(sys.argv[1])); s = [k for k in next(iter(R.values()))['pub']['pert']][0]
    rows = []; bad = 0
    for mid, d in sorted(R.items()):
        if 'pub' not in d: continue
        bases = {lab: o for lab, o in d.items()}
        P = {lab: prox(o, s) for lab, o in bases.items()}
        npos = {lab: (o['count'][2] if o['count'][0] == 'ok' else None) for lab, o in bases.items()}
        bad += sum(1 for o in bases.values() for c in [o['count']] + o['pert'][s] if c[0] != 'ok' or c[3])
        rows.append((mid, P, npos))
    print(f'models {len(rows)}; sigma {s}; non-ok or ambiguous counts: {bad}')
    print('id   npub Ppub  | null(all): n  P>=.. median  frac_npos>=1 frac_npos>=2 | null(npos>=1): n median pct')
    pcts_all, pcts_cond, sets = [], [], []
    for mid, P, npos in rows:
        pub = P['pub'][0]
        if pub is None:
            print(f'{mid[-4:]} published count ambiguous or failed: excluded'); continue
        nulls = [lab for lab in P if lab != 'pub' and P[lab][0] is not None]
        cond = [lab for lab in nulls if npos[lab] and npos[lab] >= 1]
        va = [P[l][0] for l in nulls]; vc = [P[l][0] for l in cond]
        pa = midrank(pub, va) if va else None; pc = midrank(pub, vc) if vc else None
        pcts_all.append(pa); pcts_cond.append(pc)
        sets.append(([pub] + va, [pub] + vc))
        f1 = sum(1 for l in nulls if (npos[l] or 0) >= 1) / len(nulls); f2 = sum(1 for l in nulls if (npos[l] or 0) >= 2) / len(nulls)
        print(f"{mid[-4:]} {npos['pub']} {pub:.2f} | {len(va):2d} med {st.median(va):.2f} pct {pa:.2f} f1 {f1:.2f} f2 {f2:.2f} | {len(vc):2d} "
              + (f"med {st.median(vc):.2f} pct {pc:.2f}" if vc else '-'))
    rng = random.Random(0)
    for name, pcts, idx in (('all null bases', pcts_all, 0), ('null bases with n_pos>=1', pcts_cond, 1)):
        obs = [p for p in pcts if p is not None]; m = st.mean(obs)
        usable = [S[idx] for S in sets if len(S[idx]) > 1]
        hi = lo = 0; B = 20000
        for _ in range(B):
            sim = []
            for S in usable:
                j = rng.randrange(len(S)); sim.append(midrank(S[j], S[:j] + S[j+1:]))
            ms = st.mean(sim); hi += ms >= m - 1e-12; lo += ms <= m + 1e-12
        print(f'{name}: {len(obs)} models, mean percentile of published {m:.3f} (0.5 = typical); '
              f'perm p(closer) {hi/B:.4f}, p(farther) {lo/B:.4f}; pub above null median in '
              f'{sum(1 for p in obs if p > 0.5)}, below in {sum(1 for p in obs if p < 0.5)}')
    # count typicality
    rows = [r for r in rows if r[1]['pub'][0] is not None]
    k2 = sum(1 for _, _, n in rows if n['pub'] >= 2)
    null2 = [st.mean([1 if n[l] >= 2 else 0 for l in n if l != 'pub' and n[l] is not None]) for _, _, n in rows]
    null2c = [st.mean([1 if n[l] >= 2 else 0 for l in n if l != 'pub' and n[l] and n[l] >= 1] or [0]) for _, _, n in rows]
    print(f'count: published n_pos>=2 in {k2}/{len(rows)}; expected under null (all) {sum(null2):.2f}, '
          f'under null conditioned on n_pos>=1 {sum(null2c):.2f}')
    # Poisson-binomial tail by simulation
    for nm, q in (('all', null2), ('cond', null2c)):
        B = 50000; ge = sum(1 for _ in range(B) if sum(rng.random() < p for p in q) >= k2)
        le = sum(1 for _ in range(B) if sum(rng.random() < p for p in q) <= k2)
        print(f'  P(>= {k2} | null {nm}) = {ge/B:.4f}; P(<= {k2}) = {le/B:.4f}')

if __name__ == '__main__':
    main()
