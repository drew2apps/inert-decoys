"""Compare published fold proximity (d2_sample, sigma 0.5) with the conditional null (d2_mcmc chain samples).
usage: python3 -I d2_cond.py multi.json mcmc.json [fake_start_chain.json]"""
import json, sys, statistics as st, random
R = json.load(open(sys.argv[1])); C = json.load(open(sys.argv[2])); pcts = []; sets = []
for mid, c in sorted(C.items()):
    if len(sys.argv) > 3:   # control: the "published" point is the last sample of another chain
        pp = json.load(open(sys.argv[3]))[mid]['samples'][-1]['P']
    else:
        o = R.get(mid, {}).get('pub')
        if not o: print(mid, 'no published proximity yet'); continue
        L = [x for x in o['pert']['0.5'] if x[0] == 'ok' and not x[3]]
        pp = sum(1 for x in L if x[2] != o['count'][2]) / len(L)
    v = [s['P'] for s in c['samples']]
    pct = (sum(1 for x in v if x < pp) + 0.5 * sum(1 for x in v if x == pp)) / len(v)
    pcts.append(pct); sets.append([pp] + v)
    print(f"{mid[-4:]} n_pub {c['n_pub']} accept {c['accept']:.2f} P_pub {pp:.2f} chain median {st.median(v):.2f} "
          f"range {min(v):.2f}-{max(v):.2f} percentile {pct:.2f}")
m = st.mean(pcts); rng = random.Random(1); B = 20000; hi = lo = 0
for _ in range(B):
    sim = []
    for S in sets:
        j = rng.randrange(len(S)); o = S[:j] + S[j+1:]
        sim.append((sum(1 for x in o if x < S[j]) + 0.5 * sum(1 for x in o if x == S[j])) / len(o))
    ms = st.mean(sim); hi += ms >= m - 1e-12; lo += ms <= m + 1e-12
print(f'{len(pcts)} models: mean percentile {m:.3f}; above median {sum(p > .5 for p in pcts)}, below {sum(p < .5 for p in pcts)}; '
      f'perm p(closer) {hi/B:.3f}, p(farther) {lo/B:.3f}')
