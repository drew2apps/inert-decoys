# Second implementation of the DFC_R (X = ME) substituted-Delta5 slices: the builder, Hurwitz expansion, region
# substitution and truncated products of myslice.py / mybuild.py (no code shared with pencil_sliced.py or build.py).
# For every (t,a,b) slice it records: term count, negative count, a SHA-256 of the terms in the canonical order of
# the polynomial ring (variables INNER, lex), exact values at the 3 points of pencil_sliced.py (seed 20261219, entries
# 1..9), and values mod p = 2^61 - 1 at 3 random points with coordinates in [1, p) (seed 20261220) for comparison with
# an independent evaluation (modp_direct.py).
# usage (from this folder): CLAIMDIR=claims WORKER=i python3 -I second_slice.py  ->  appends JSON lines to second_w<i>.jsonl
import sys, os, json, random, time, resource, hashlib, glob, re, ast
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
sys.argv = ['myslice.py', 'DFC_R']
exec(open('myslice.py').read().split("if __name__")[0])
P61 = (1 << 61) - 1
Wt = ['hM','hMp','hE','hF','hMpE','hMpF','a','b','u1','u2','u3','u4','tau','z','t']
random.seed(20261219); PTS = [{w: random.randint(1, 9) for w in Wt} for _ in range(3)]
random.seed(20261220); MPTS = [{w: random.randrange(1, P61) for w in Wt} for _ in range(3)]
# slice keys and term counts of the first implementation (for ordering and the memory gate only)
first = {}
for f in glob.glob('../w*.log') + glob.glob('../shard*.log'):
    for line in open(f):
        m = re.match(r"slice (\{.*?\}): terms (\d+) ", line)
        if m and 'vals' in line:
            d = ast.literal_eval(m.group(1)); first[(d['t'], d['a'], d['b'])] = int(m.group(2))
CLAIM = os.environ.get('CLAIMDIR', 'claims'); os.makedirs(CLAIM, exist_ok=True)
WK = int(os.environ.get('WORKER', '0')); OUT = 'second_w%d.jsonl' % WK
GB_PER_MTERM = float(os.environ.get('GB_PER_MTERM', '0.2'))
done = set()
for f in glob.glob('second_w*.jsonl'):
    for line in open(f): done.add(tuple(json.loads(line)['slice']))
def avail_gb():
    for line in open('/proc/meminfo'):
        if line.startswith('MemAvailable'): return int(line.split()[1]) / 2**20
# worker 0 takes the largest slices first, the others the smallest first (keeps at most one very large slice in memory)
order = sorted(first, key=lambda k: -first[k]) if WK == 0 else sorted(first, key=lambda k: first[k])
for c in os.listdir(CLAIM):          # claims left by an earlier run of this worker that never finished
    if open(os.path.join(CLAIM, c)).read() == str(WK) and tuple(map(int, c.split('_'))) not in done:
        os.remove(os.path.join(CLAIM, c))
for T in order:
    if T in done: continue
    need = 1.0 + GB_PER_MTERM * first[T] / 1e6
    while avail_gb() < need: time.sleep(30)
    try:
        fd = os.open(os.path.join(CLAIM, '%d_%d_%d' % T), os.O_CREAT | os.O_EXCL | os.O_WRONLY); os.write(fd, str(WK).encode()); os.close(fd)
    except FileExistsError:
        continue
    t0 = time.time(); S = slice_poly(T)
    if S is None:
        rec = dict(slice=list(T), terms=0, negative=0); open(OUT, 'a').write(json.dumps(rec) + '\n'); continue
    t1 = time.time()
    neg = sum(1 for c in S.coeffs() if c < 0)
    h = hashlib.sha256()
    for i in range(len(S)): h.update(repr((S.monomial(i), int(S.coefficient(i)))).encode())
    vals = [int(S(*[pt[w] for w in INNER])) * pt['t']**T[0] * pt['a']**T[1] * pt['b']**T[2] for pt in PTS]
    mvals = [int(S(*[pt[w] for w in INNER])) * pow(pt['t'], T[0], P61) * pow(pt['a'], T[1], P61) * pow(pt['b'], T[2], P61) % P61 for pt in MPTS]
    rec = dict(slice=list(T), terms=len(S), negative=neg, sha256=h.hexdigest(), vals=[str(x) for x in vals],
               modp=[str(x) for x in mvals], sec=round(t1 - t0, 1), sec_checks=round(time.time() - t1, 1),
               maxrss_gb=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20, 2))
    open(OUT, 'a').write(json.dumps(rec) + '\n'); print(rec['slice'], rec['terms'], rec['negative'], rec['sec'], rec['maxrss_gb'], flush=True)
    del S
