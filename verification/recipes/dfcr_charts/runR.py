# DFC_R: chart one condition per d0-slice, both cases (chartR.py), expanding pieces with a negative coefficient in
# c0..c5. Records (append, restart-safe per slice-case) in results_R.jsonl: per slice-case image terms, pieces, pieces
# with a negative coefficient, expanded terms, final negatives, the exact point identity, values mod 2^61-1 at 3 points.
# usage: python3 -I runR.py NAME [d0,...]        NAME in Wz, FBZ0, FBKc, FBKm1, or NAME+'ctl' (planted control:
#        the largest coefficient of the smallest slice lowered by 10^30)
import sys, os, json, time, random, resource
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); sys.path.insert(0, HERE); sys.path.insert(0, ROOT)
from lib import jstore
WORK = os.environ.get('RECIPE_WORK', os.path.join(ROOT, 'out', 'dfcr_charts')); os.makedirs(WORK, exist_ok=True); os.chdir(WORK)
import chartR as R
P61 = 2 ** 61 - 1; inv = lambda a: pow(a % P61, P61 - 2, P61)
PTS = [[random.Random(2000 + i).randrange(1, P61) for _ in range(14)] for i in range(3)]
RES = os.environ.get('R_RES', 'results_R.jsonl')
name = sys.argv[1]; ctl = name.endswith('ctl'); base = name[:-3] if ctl else name
man = json.load(open('R_%s/MANIFEST.json' % base)); keys = sorted(man, key=man.get)
SEL = [int(x) for x in sys.argv[2].split(',')] if len(sys.argv) > 2 else [int(k) for k in keys]
def evd(d, x):
    s = 0
    for e, c in d.items():
        tt = c % P61
        for xi, k in zip(x, e):
            if k: tt = tt * pow(xi, k, P61) % P61
        s = (s + tt) % P61
    return s
def gs(P, Q, e, f, y, z, m):
    g1 = (P*Q*(e*z+f*z-m*y-m*z-y*z) + P*(e*f*z+e*y*z-2*f*m*y-f*m*z-m*y*z) + Q*(e*f*z-f*m*y-m*y*z)) % P61
    g0 = (P*Q*(e*z+f*z+z*z) + P*e*f*z + Q*(e*f*z+e*z*z)) % P61
    kap = (P*Q*z + P*(f*z+y*z) + Q*f*z) % P61
    return g0, g1, kap
def rhs(case, d, X, ds):
    P, Q = X['hMp'], X['hMpp']; u, v, t = X['u'], X['v'], X['sig']; m, z = X['hME'], X['hMpF']
    if case == 'A':
        f = X['hF']; y = (f + u) % P61; _, g1e0, kap = gs(P, Q, 0, f, y, z, m)
        e = (v - g1e0) * inv(kap) % P61; g0, g1, _ = gs(P, Q, e, f, y, z, m); s = (g0 + t) * inv(g1) % P61; dens = [z, g1, kap]
    else:
        y = X['hMppF']; f = (y + u) % P61; e = (m * (u + y + z) + v) * inv(z) % P61; g0, g1, kap = gs(P, Q, e, f, y, z, m)
        den = g1 * (e + m) * u * (1 + t) % P61; s = (g0 * (e + m) * u + g1 * (e * f + 2 * e * z) * t) * inv(den) % P61; dens = [z, den, z]
    q = m * y * s * inv(z) % P61
    val = evd(d, [X[n] for n in ['c0', 'c1', 'b1', 'b2', 'b3', 'b4', 'hMp', 'hMpp']] + [e, f, m, q, y, z])
    for dn, k in zip(dens, ds): val = val * pow(dn, k, P61) % P61
    return val
SPLITV = ['u', 'hMp', 'hMpp', 'hME', 'hMpF', 'hMppF', 'hF', 'sig', 'v']   # non-c variables: splitting by their degree keeps chart monomials apart
LIM = int(float(os.environ.get('R_LIM', '2e5')))
def split_expand(V, k):
    """expand V in c0..c5 part by part (parts = coefficients of a non-c variable, recursively, while V is large);
    parts with no negative coefficient are skipped. Returns (expanded terms, negative coefficients after expansion)."""
    if R.nneg(V) == 0: return 0, 0
    while k < len(SPLITV) and R.deg(V, SPLITV[k]) <= 0: k += 1
    if len(V) <= LIM or k == len(SPLITV):
        X = R.expand(V); return len(X), R.nneg(X)
    var = SPLITV[k]; ex = fn = 0
    for j, part in enumerate(R.coefs(V, var)):
        if not part.is_zero(): a, b = split_expand(part, k + 1); ex += a; fn += b
    return ex, fn
recs = [json.loads(l) for l in open(RES)] if os.path.exists(RES) else []
def rss(): return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1048576, 2)
for d0 in SEL:
    part = jstore.load('R_%s/%d.json' % (base, d0))
    if ctl:
        if str(d0) != keys[0]: continue
        e0 = max(part, key=part.get); part[e0] -= 10 ** 30
    vals = [evd(part, pt) for pt in PTS]; p = R.lift(part)
    for case in 'AB':
        if any(r['name'] == name and r['case'] == case and r['d0'] == d0 for r in recs): continue
        t0 = time.time(); X = {n: random.Random(31 * d0 + ord(case)).randrange(1, 1000) for n in R.NEW}; X['hM'] = 0
        XV = [X[n] for n in R.NEW]; st = dict(image=0, pieces=0, pieces_neg=0, neg_coeffs=0, expanded=0, final_neg=0, acc=0)
        def report(k, V):
            st['image'] += len(V); st['pieces'] += 1; st['acc'] = (st['acc'] + int(V(*XV)) * X['sig'] ** k[0] * X['v'] ** k[1]) % P61
            ng = R.nneg(V)
            if ng:
                st['pieces_neg'] += 1; st['neg_coeffs'] += ng; ex, fn = split_expand(V, 0); st['expanded'] += ex; st['final_neg'] += fn
        R.blocks(p, case, report)
        ident = st.pop('acc') == rhs(case, part, X, [R.LAST['d1'], R.LAST['d2'], R.LAST['d3']])
        r = dict(name=name, case=case, d0=d0, expand_mode='split<=%d' % LIM, n_in=len(part), vals=vals, point_identity=ident, **st,
                 sec=round(time.time() - t0, 1), maxrss_gb=rss())
        with open(RES, 'a') as fh: fh.write(json.dumps(r) + '\n')
        recs.append(r); print(r, flush=True)
