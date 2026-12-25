# Sum the per-slice results of sharded runs (pencil_sliced.py / chart_sliced.py logs) and compare the summed
# random-point values with the independent exact evaluation printed by each shard.
# usage: python3 -I combine_slices.py [--expect N] LOG...   (N = number of slices the run must contain)
# The last line is PASS only if every slice has negative 0, the slice count equals N (when given), and the summed
# values equal the independent exact values at every point; the exit code is 0 exactly then.
import re, sys, ast
args = sys.argv[1:]; EXPECT = None
if args[:1] == ['--expect']: EXPECT = int(args[1]); args = args[2:]
tot = neg = 0; nsl = 0; vals = None; direct = {}; bneg = 0; byt = {}
seen = {}
nb = 0; negslices = []
for f in args:
    for line in open(f):
        m = re.match(r'slice (\{.*?\}): terms (\d+) negative (\d+)(.*)vals (\[.*\])', line)
        if m:
            key = m.group(1)
            if key in seen: continue          # a resumed run may repeat a slice
            seen[key] = 1
            n, g = int(m.group(2)), int(m.group(3)); v = ast.literal_eval(m.group(5))
            tot += n; neg += g; nsl += 1
            if g: negslices.append(key)
            td = ast.literal_eval(key)['t']; byt.setdefault(td, [0, 0]); byt[td][0] += n; byt[td][1] += g
            for b in re.findall(r'boundary \S+=0: terms \d+ negative (\d+)', m.group(4)): bneg += int(b); nb += 1
            vals = v if vals is None else [x + y for x, y in zip(vals, v)]
        m = re.match(r'(?:POINT|point) (\d+).*direct (-?\d+(?:/\d+)?)', line)
        if m: direct.setdefault(int(m.group(1)), set()).add(m.group(2))
for k in sorted(byt): print(f't^{k}: terms {byt[k][0]} negative {byt[k][1]}')
print('slices', nsl, 'TOTAL terms', tot, 'negative', neg, *(('boundary records', nb, 'boundary negatives', bneg) if nb else ()))
ok = True
for j, v in enumerate(vals or []):
    ds = direct.get(j, set())
    good = len(ds) == 1 and str(v) == next(iter(ds))
    ok &= good; print(f'point {j}:', 'match' if good else f'MISMATCH sum {v} direct {ds}')
print('ALL POINTS MATCH' if ok and vals else 'POINT CHECK FAILED')
fails = []
if not (ok and vals): fails.append('point check')
if neg or bneg: fails.append(f'negative coefficients in {len(negslices)} slices' + (f' and {bneg} boundary terms' if bneg else ''))
if EXPECT is not None and nsl != EXPECT: fails.append(f'{nsl} slices, expected {EXPECT}')
print('PASS' if not fails else 'FAIL: ' + '; '.join(fails))
sys.exit(0 if not fails else 1)
