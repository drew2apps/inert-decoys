# Per-slice comparison of the two implementations of the DFC_R substituted-Delta5 slices.
# First: ../w*.log, ../shard*.log (pencil_sliced.py). Second: second_w*.jsonl (second_slice.py).
# Independent values mod p: modp_direct.json (modp_direct.py).
# PASS requires, for all 876 slices: equal term counts, negative 0 in both, equal exact values at the 3 small points,
# and the second implementation's values mod p equal to the independent evaluation at all 3 random points.
import glob, json, re, ast, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
EXPECTED = 876
first = {}
for f in glob.glob('../w*.log') + glob.glob('../shard*.log'):
    for line in open(f):
        m = re.match(r"slice (\{.*?\}): terms (\d+) negative (\d+) .*vals (\[.*\])", line)
        if m:
            dd = ast.literal_eval(m.group(1)); k = (dd['t'], dd['a'], dd['b'])
            first[k] = (int(m.group(2)), int(m.group(3)), [int(x) for x in ast.literal_eval(m.group(4))])
second = {}
for f in glob.glob('second_w*.jsonl'):
    for line in open(f):
        r = json.loads(line); second[tuple(r['slice'])] = r
direct = {tuple(int(x) for x in k.split(',')): v for k, v in json.load(open('modp_direct.json')).items()}
bad = []; terms1 = terms2 = 0; neg1 = neg2 = 0
for k in sorted(set(first) | set(second) | set(direct)):
    a, b, c = first.get(k), second.get(k), direct.get(k)
    if a is None or b is None or c is None: bad.append((k, 'missing', a is None, b is None, c is None)); continue
    terms1 += a[0]; terms2 += b['terms']; neg1 += a[1]; neg2 += b['negative']
    if a[0] != b['terms']: bad.append((k, 'terms', a[0], b['terms']))
    if a[1] or b['negative']: bad.append((k, 'negative', a[1], b['negative']))
    if [int(x) for x in b['vals']] != a[2]: bad.append((k, 'small-point values'))
    if b['modp'] != c: bad.append((k, 'mod-p values'))
n = len(set(first) & set(second) & set(direct))
print(f'slices: first {len(first)}, second {len(second)}, independent mod-p {len(direct)}, in all three {n}')
print(f'terms: first {terms1}, second {terms2}; negatives: first {neg1}, second {neg2}')
for x in bad[:20]: print('PROBLEM', x)
ok = not bad and n == EXPECTED
print('PASS' if ok else f'FAIL ({len(bad)} problems; {n} of {EXPECTED} slices compared)')
sys.exit(0 if ok else 1)
