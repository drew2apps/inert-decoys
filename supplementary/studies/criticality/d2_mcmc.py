"""Conditional null: random points inside the published point's own count region.
Metropolis random walk in log k from the published k (proposal N(0, 0.3^2 I) on the nonzero rates), restricted to
n_pos(k) == n_pos(k_pub) (exact msolve count, as d2_sample.count) and to the box |log k - log k_pub|_inf <= log 10.
Every `thin` steps the current point is a sample; its fold proximity P_0.5 (M perturbations) is computed as in
d2_sample. Uniform target on the region within the box (symmetric proposal, accept/reject on membership).
usage: python3 -I d2_mcmc.py extraction.json multi.json out.json ID[,ID...] [steps thin M seed]"""
import json, sys, os, math, random
from fractions import Fraction as Fr
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import d2_sample as D

def job(args):
    mid, m, steps, thin, M, seed, _start = args
    rng = random.Random(seed)
    kp = [Fr(r['k']) for r in m['reactions']]
    if args[-1] is not None: kp = [Fr(v) for v in args[-1]]   # control: start from a given point (fake 'published')
    pos = [i for i, k in enumerate(kp) if k > 0]
    lk0 = {i: math.log(float(kp[i])) for i in pos}
    c0 = D.count(m, kp); n0 = c0[2]
    cur = dict(lk0); acc = 0; samples = []
    for t in range(1, steps + 1):
        prop = {i: cur[i] + rng.gauss(0, 0.3) for i in pos}
        if max(abs(prop[i] - lk0[i]) for i in pos) <= math.log(10):
            kv = [D.rat(math.exp(prop[i])) if i in prop else Fr(0) for i in range(len(kp))]
            c = D.count(m, kv)
            if c[0] == 'ok' and not c[3] and c[2] == n0: cur = prop; acc += 1
        if t % thin == 0:
            base = [D.rat(math.exp(cur[i])) if i in cur else Fr(0) for i in range(len(kp))]
            L = []
            for _ in range(M):
                kv = list(base)
                for i in pos: kv[i] = D.rat(float(base[i]) * math.exp(0.5 * rng.gauss(0, 1)))
                L.append(D.count(m, kv))
            ok = [c for c in L if c[0] == 'ok' and not c[3]]
            samples.append({'t': t, 'P': sum(1 for c in ok if c[2] != n0) / max(len(ok), 1), 'n_ok': len(ok),
                            'dist_from_pub_inf': max(abs(cur[i] - lk0[i]) for i in pos), 'k': [str(v) for v in base]})
    return mid, {'n_pub': n0, 'accept': acc / steps, 'samples': samples}

if __name__ == '__main__':
    X = json.load(open(sys.argv[1])); out = sys.argv[3]; ids = sys.argv[4].split(',')
    steps, thin, M, seed = (int(a) for a in (sys.argv[5:9] if len(sys.argv) > 8 else (60, 5, 12, 3)))
    res = json.load(open(out)) if os.path.exists(out) else {}
    fake = json.load(open(os.environ['FAKEPUB'])) if os.environ.get('FAKEPUB') else None
    tasks = [(mid, X[mid], steps, thin, M, seed + j, fake[mid]['samples'][-1]['k'] if fake else None)
             for j, mid in enumerate(ids) if mid not in res]
    with Pool(int(os.environ.get('NPROC', '2'))) as P:
        for mid, o in P.imap_unordered(job, tasks):
            res[mid] = o; json.dump(res, open(out, 'w'))
            print(mid, o['n_pub'], round(o['accept'], 2), [round(s['P'], 2) for s in o['samples']], flush=True)
