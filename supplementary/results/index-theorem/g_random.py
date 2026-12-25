"""Kill test K2: random conservative mass-action networks (species weights l > 0, every reaction preserves l;
complexes of molecularity <= 2). Sample positive steady states; at every unstable state with p0 < 0 record whether
some conserved X has nR(r_X)-nR(p) not in {0,1} (forced) and whether some X fires (exact Q2).
Usage: python3 -I g_random.py nnets seed"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json, random, itertools, time, signal
import numpy as np
from fractions import Fraction as Fr
import gfast, glib
import gsiphon as crnlib
NOBSS = len(sys.argv) > 3 and sys.argv[3] == 'nobss'
nnets, seed = int(sys.argv[1]), int(sys.argv[2])
rr = random.Random(seed); rng = np.random.default_rng(seed)
found = []; stats = dict(nets=0, states=0, saddles=0, saddle_forced=0, saddle_fire=0, K1=0, stable_fire=0)
def handler(*a): raise TimeoutError
signal.signal(signal.SIGALRM, handler)
t0 = time.time()
while stats['nets'] < nnets and time.time() - t0 < 780:
    n = rr.randint(3, 5); S = ['S%d' % i for i in range(n)]
    l = [rr.randint(1, 2) for _ in S]
    cx = [()] + [(i,) for i in range(n)] + [tuple(sorted(c)) for c in itertools.combinations_with_replacement(range(n), 2)]
    cx = [c for c in cx if c]
    wt = lambda c: sum(l[i] for i in c)
    pairs = [(a, b) for a in cx for b in cx if a != b and wt(a) == wt(b)]
    if len(pairs) < 3: continue
    rx = rr.sample(pairs, min(len(pairs), rr.randint(4, 7)))
    rxs = [('+'.join(S[i] for i in a), '+'.join(S[i] for i in b)) for a, b in rx]
    N, Y = glib.thmD.mats(S, rxs)
    if NOBSS:
        Yn = np.array(Y); Pn = np.array(Y) + np.array(N)
        try:
            if crnlib.critical_siphons_ok(Yn, Pn, np.array(N, float)) is not True: continue
        except Exception: continue
    if any(all(N[i][j] == 0 for j in range(len(rxs))) for i in range(n)): continue
    try:
        signal.alarm(20)
        draw = glib.thmD.flux_sampler(N, rng)
        signal.alarm(0)
    except Exception:
        signal.alarm(0); continue
    stats['nets'] += 1
    for it in range(40):
        try:
            signal.alarm(10)
            v = draw()
            if v is None: signal.alarm(0); continue
            x = glib.randx(S, rr, 4)
            a = gfast.analyse(S, N, Y, x, v)
            if a['cl'] == 0: signal.alarm(0); break
            nP = gfast.n_rhp(a['P']); stats['states'] += 1
            J = gfast.jac(N, Y, v, x); forced = False; fire = False
            for X, e in a['per'].items():
                i = S.index(X)
                _, R = gfast.strip_low(gfast.cpoly([[c for b, c in enumerate(r) if b != i] for k, r in enumerate(J) if k != i]))
                nR = gfast.n_rhp(R)
                f = nR - nP not in (0, 1)
                if f and not e['fires']: stats['K1'] += 1
                forced |= f; fire |= e['fires']
            signal.alarm(0)
        except (TimeoutError, RuntimeError, ZeroDivisionError):
            signal.alarm(0); continue
        if nP == 0 and fire: stats['stable_fire'] += 1
        if a['p0'] < 0:
            stats['saddles'] += 1; stats['saddle_forced'] += forced; stats['saddle_fire'] += fire
            if not fire or not forced:
                found.append(dict(species=S, l=l, rx=rxs, x=[str(q) for q in x], v=[str(q) for q in v], nP=nP, forced=forced, fire=fire,
                                  per={X: dict(r0pos=bool(e['r0'] > 0), fires=e['fires']) for X, e in a['per'].items()}))
print(json.dumps(stats), 'noforce/nofire saddles:', len(found), 'secs', round(time.time() - t0))
json.dump(dict(stats=stats, cases=found[:30]), open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'random_s%d%s.json' % (seed, '_nobss' if NOBSS else '')), 'w'), indent=1)
