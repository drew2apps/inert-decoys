"""Tie check. Published rate constants often repeat one SBML parameter in several reactions, or are near-cancelling
(0252: 7211 vs 7211.2). Independent perturbation breaks such ties. Here: fold proximity of the published point under
(i) independent perturbation of every nonzero rate and (ii) tied perturbation (one factor per distinct published value,
applied to every reaction with that value). sigma 0.5, M perturbations each, exact msolve counts (d2_sample.count).
usage: python3 -I d2_ties.py extraction.json out.json ID[,ID...] [M seed]"""
import sys, os, json, math, random
from fractions import Fraction as Fr
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import d2_sample as D

def job(a):
    mid, m, M, seed = a; rng = random.Random(seed)
    kp = [Fr(r['k']) for r in m['reactions']]; nz = [i for i, k in enumerate(kp) if k]
    vals = sorted(set(kp[i] for i in nz)); c0 = D.count(m, kp); out = {'count': c0, 'n_rates': len(nz), 'n_distinct': len(vals)}
    for mode in ('indep', 'tied'):
        ch = 0; ok = 0
        for _ in range(M):
            f = {v: math.exp(0.5 * rng.gauss(0, 1)) for v in vals}
            kv = list(kp)
            for i in nz: kv[i] = D.rat(float(kp[i]) * (f[kp[i]] if mode == 'tied' else math.exp(0.5 * rng.gauss(0, 1))))
            c = D.count(m, kv)
            if c[0] == 'ok' and not c[3]: ok += 1; ch += c[2] != c0[2]
        out[mode] = [ch, ok]
    return mid, out

if __name__ == '__main__':
    X = json.load(open(sys.argv[1])); ids = sys.argv[3].split(',')
    M, seed = (int(a) for a in (sys.argv[4:6] if len(sys.argv) > 5 else (16, 5)))
    res = {}
    with Pool(int(os.environ.get('NPROC', '2'))) as P:
        for mid, o in P.imap_unordered(job, [(mid, X[mid], M, seed + j) for j, mid in enumerate(ids)]):
            res[mid] = o; json.dump(res, open(sys.argv[2], 'w')); print(mid[-4:], o, flush=True)
