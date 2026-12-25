# Sliced, restartable gated-LP certificate run for Delta5(Q_t) on a shift chart of {D6 > 0} (X = M).
#   T: hMpp = hE + tau  (covers P2 and P1b),  S: hE = hMpp + sig (covers P1a, boundary hMpp = hE included)
# For every G-slice alpha (fixed degrees in t, a, b[, u1..u4]) find L_alpha, s1_alpha >= 0 (coefficientwise, exact
# rationals) with  L_alpha * P_alpha - s1_alpha * g  having nonnegative coefficients, g = D6/(positive prefactor).
# One gzip JSON checkpoint per slice in OUT/<key>.json.gz (atomic rename); existing checkpoints are skipped.
# Parallel: run N copies with SHARD=i/N (static) or CLAIM=1 (dynamic, O_EXCL claim files in OUT/claims).
# Order per slice: positive -> LP with L = 1 -> (chart T) P1b chart image (chartfb.py) -> LP with L of degree 2, 3.
# NOFB=1 disables the chart fallback (then the certificate is self-contained for P2 and P1b).
# REDO_FAILED=1 recomputes slices whose checkpoint says FAILED (after an improvement of cert.py).
# usage: [SHARD=i/N] [CLAIM=1 CLAIMDIR=dir] [LIMIT=k] [PLANT=negD] python3 -I worker.py NET CH OUTDIR
import sys, os, json, gzip, time, hashlib, random
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from gslicer import Slicer
from cert import certify, check
from d5slices import mem
import sympy as sp, flint
from fractions import Fraction as Fr
NET, CH, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
SI, SN = map(int, os.environ.get('SHARD', '0/1').split('/')); CLAIM = os.environ.get('CLAIM') == '1'
LIMIT = int(os.environ.get('LIMIT', '0')); REDO = os.environ.get('REDO_FAILED') == '1'
if os.environ.get('PLANT') == 'negD':
    import d5slices as _d
    _setup = _d.setup
    def setup2(NET, CH):
        s = _setup(NET, CH); t = sp.Symbol('t')
        s['q'] = [sp.expand(2 * s['q'][i].subs(t, 0) - s['q'][i]) for i in range(7)]   # r - t*lam*D
        return s
    import gslicer; gslicer.setup = setup2
os.makedirs(OUT, exist_ok=True); CLAIMDIR = os.environ.get('CLAIMDIR', os.path.join(OUT, 'claims')); os.makedirs(CLAIMDIR, exist_ok=True)
sl = Slicer(NET, CH); H, G = sl.H, sl.G
g = {tuple(int(x) for x in m): int(c) for m, c in sp.Poly(sl.s['D6c'], *sp.symbols(H)).as_dict().items()}
ctx = sl.cH
import chartfb
FB = None if os.environ.get('NOFB') == '1' else (chartfb.setup(g) if CH == 'T' else chartfb.setup_S(g))
FBPTS = [[random.Random(99 + j).randint(1, 9) for _ in chartfb.RV] for j in range(2)]
FBNAME = 'chart P1b' if CH == 'T' else 'chart P1a'
FBIMG = chartfb.image if CH == 'T' else chartfb.image_S
import cert as _cert
_cert.LVARS_R = [H.index(x) for x in ('hME', 'hE', 'tau', 'sig', 'hMpp', 'hMp', 'hMpE') if x in H]
if os.environ.get('LTRIES'): _cert.LTRIES = [(int(a), None if b == 'all' else 'R') for a, b in (x.split(':') for x in os.environ['LTRIES'].split(','))]
targets = sl.targets()
rng = random.Random(20261224); PTS = [[rng.randint(1, 9) for _ in H] for _ in range(3)]
def fname(T): return os.path.join(OUT, '_'.join(map(str, T)) + '.json.gz')
def claim(T):
    try: os.close(os.open(os.path.join(CLAIMDIR, '_'.join(map(str, T))), os.O_CREAT | os.O_EXCL | os.O_WRONLY)); return True
    except FileExistsError: return False
order = targets if CLAIM else targets[SI::SN]
if os.environ.get('KEYS'): order = [tuple(int(x) for x in k.split(',')) for k in os.environ['KEYS'].split(';')]
if CLAIM: st = (len(targets) * SI) // SN; order = targets[st:] + targets[:st]
json.dump({'NET': NET, 'CH': CH, 'H': H, 'G': G, 'g': [[list(k), v] for k, v in g.items()], 'targets': len(targets), 'points': PTS},
          open(os.path.join(OUT, 'meta.json'), 'w'))
print(NET, CH, 'targets', len(targets), 'this worker', len(order), flush=True)
done = 0
for T in order:
    if os.path.exists(fname(T)):
        if not REDO: continue
        if not json.load(gzip.open(fname(T), 'rt')).get('how', '').startswith('FAILED'): continue
    if CLAIM and not claim(T): continue
    t0 = time.time(); S = sl.slice(T); ts = time.time() - t0
    if S is None: rec = dict(key=list(T), terms=0)
    else:
        P = {tuple(int(x) for x in m): int(c) for m, c in zip(S.monoms(), S.coeffs())}
        nneg = sum(1 for c in P.values() if c < 0)
        hsh = hashlib.sha256(json.dumps(sorted([list(m) + [c] for m, c in P.items()])).encode()).hexdigest()
        t1 = time.time(); fb = None
        try:
            r = certify(P, g, ctx, Ldegs=())                    # L = 1 only
            if r['how'] == 'FAILED' and FB is not None:         # chart fallback on P1b (P2 is covered by the P2 run)
                R = FBIMG(P, FB); nneg_fb = sum(1 for c in R.coeffs() if c < 0)
                fb = dict(terms=len(R), negative=nneg_fb, vals=[str(R(*pt)) for pt in FBPTS])
                if CH == 'S': fb['sig0_terms'] = len(R.subs({'sig': 0}))
                del R
                if nneg_fb == 0: r = dict(L=None, s1=None, how=FBNAME, t=time.time() - t1)
            if r['how'] == 'FAILED': r = certify(P, g, ctx)     # multipliers L of degree 2, 3
        except Exception as ex: r = dict(L=None, s1=None, how='FAILED ' + repr(ex)[:200], t=time.time() - t1)
        vals = [str(S(*pt)) for pt in PTS]
        rec = dict(key=list(T), terms=len(P), neg=nneg, sha256=hsh, how=r['how'], vals=vals, t_slice=round(ts, 2), t_cert=round(r['t'], 2),
                   L=[[list(k), str(v)] for k, v in r['L'].items()] if r['L'] else None,
                   s1=[[list(k), str(v)] for k, v in r['s1'].items()] if r['s1'] is not None else None, chart=fb)
    tmp = fname(T) + '.tmp'
    with gzip.open(tmp, 'wt') as f: json.dump(rec, f)
    os.replace(tmp, fname(T))
    done += 1
    print(T, rec.get('terms'), rec.get('neg'), rec.get('how'), rec.get('t_slice'), rec.get('t_cert'), f'{mem():.2f}GB', flush=True)
    if LIMIT and done >= LIMIT: break
print('worker finished', done, flush=True)
