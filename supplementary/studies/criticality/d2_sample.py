"""D2 study: are published rate constants special? Exact-count sampling with msolve.

For a model and a rate-constant vector k (T = conservation totals from the model's initial values, held fixed):
 count(k) = (n_real, n_pos) of solutions off the coordinate hyperplanes (msolve real-root isolation, via the
 L11 builder exact_pub.build/run, imported unchanged).
Base points: the published k, S shuffled copies (published values permuted across reactions with k > 0), and U
log-uniform draws over [min, max] of the published nonzero k.
Fold proximity of a base point at radius sigma: fraction of M perturbations k' = k * exp(sigma * g), g ~ N(0, I),
for which n_pos(k') != n_pos(k) (and separately n_real(k') != n_real(k)).
Rates are rounded to 6 significant digits as exact rationals (m * 10^e).
usage: python3 -I d2_sample.py extraction.json out.json ID[,ID...] [S U M seed]
"""
import json, sys, os, math, random
from fractions import Fraction as Fr
from multiprocessing import Pool
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'exact-steady-state-counts'))
import exact_pub  # build/run unchanged

SIGMAS = [float(x) for x in os.environ.get('SIGMAS', '0.5').split(',')]

def rat(v):
    if v == 0: return Fr(0)
    e = math.floor(math.log10(v)) - 5
    mant = round(v / 10**e)
    return Fr(mant) * (Fr(10)**e)

def run1(m, timeout):
    # copy of exact_pub.run with one msolve thread (several processes run in parallel)
    import tempfile, subprocess
    b = exact_pub.build(m)
    if b is None: return {'status': 'no_reactions'}
    n, eqs, nw = b
    names = [f'x{i}' for i in range(n)] + ['z']
    P = [exact_pub.poly_str(d, names) for d in eqs]
    if any(p is None for p in P): return {'status': 'zero_equation'}
    P.append('z*' + '*'.join(names[:n]) + '-1')
    with tempfile.TemporaryDirectory() as td:
        fi, fo = os.path.join(td, 'in.ms'), os.path.join(td, 'out.ms')
        open(fi, 'w').write(','.join(names) + '\n0\n' + ',\n'.join(P) + '\n')
        try:
            subprocess.run(['msolve', '-f', fi, '-o', fo, '-t', '1', '-p', os.environ.get('MSPREC', '64')], timeout=timeout, capture_output=True)
        except subprocess.TimeoutExpired:
            return {'status': 'timeout'}
        if not os.path.exists(fo): return {'status': 'msolve_failed'}
        return exact_pub.parse_out(open(fo).read(), n)

def count(m, kvals):
    mm = dict(m); R = []
    for rx, kv in zip(m['reactions'], kvals):
        r2 = dict(rx); r2['k'] = str(kv); R.append(r2)
    mm['reactions'] = R
    res = run1(mm, 30)
    return (res.get('status'), res.get('n_real'), res.get('n_pos'), res.get('n_ambiguous', 0))

def job(args):
    mid, m, label, base, M, seed = args
    rng = random.Random(seed)
    pos = [i for i, k in enumerate(base) if k != 0]
    c0 = count(m, base)
    out = {'label': label, 'base': [str(k) for k in base], 'count': c0, 'pert': {}}
    for s in SIGMAS:
        L = []
        for _ in range(M):
            kv = list(base)
            for i in pos:
                kv[i] = rat(float(base[i]) * math.exp(s * rng.gauss(0, 1)))
            L.append(count(m, kv))
        out['pert'][str(s)] = L
    return mid, out

def main():
    X = json.load(open(sys.argv[1])); out = sys.argv[2]; ids = sys.argv[3].split(',')
    S, U, M, seed = (int(a) for a in (sys.argv[4:8] if len(sys.argv) > 7 else (15, 15, 20, 1)))
    res = json.load(open(out)) if os.path.exists(out) else {}
    tasks = []
    for j, mid in enumerate(ids):
        if mid in res: continue
        m = X[mid]
        kp = [Fr(r['k']) for r in m['reactions']]
        nz = [k for k in kp if k > 0]
        rng = random.Random(seed * 1000 + j)
        lo, hi = math.log(float(min(nz))), math.log(float(max(nz)))
        tasks.append((mid, m, 'pub', kp, M, rng.randrange(10**9)))
        for s in range(S):
            perm = nz[:]; rng.shuffle(perm); it = iter(perm)
            tasks.append((mid, m, f'shuf{s}', [next(it) if k > 0 else Fr(0) for k in kp], M, rng.randrange(10**9)))
        for u in range(U):
            tasks.append((mid, m, f'logu{u}', [rat(math.exp(rng.uniform(lo, hi))) if k > 0 else Fr(0) for k in kp], M, rng.randrange(10**9)))
    with Pool(int(os.environ.get('NPROC', '2'))) as P:
        for mid, o in P.imap_unordered(job, tasks):
            res.setdefault(mid, {})[o['label']] = o
            json.dump(res, open(out, 'w'))
            if o['label'] == 'pub': print(mid, o['count'], flush=True)

if __name__ == '__main__':
    main()
