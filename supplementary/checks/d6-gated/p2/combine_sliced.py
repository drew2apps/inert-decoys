# Combine check for chart_sliced.py logs: every slice once, slice values summed at each test point
# equal the directly evaluated chart image of Delta5 there.  Usage: python3 -I combine_sliced.py NTARGETS log1 log2 ...
import re, ast, sys
from fractions import Fraction as Fr
ntar = int(sys.argv[1]); seen = {}; direct = {}; terms = neg = 0; bnd = {}
for fn in sys.argv[2:]:
    for line in open(fn):
        m = re.match(r'slice (\{.*?\}): terms (\d+) negative (\d+)(.*) vals (\[.*\])', line)
        if m:
            T = tuple(ast.literal_eval(m.group(1)).values()); v = ast.literal_eval(m.group(5))
            if T in seen:
                assert seen[T][0] == v, ('slice values differ between runs', T); continue
            seen[T] = (v, int(m.group(2)), int(m.group(3)))
            terms += int(m.group(2)); neg += int(m.group(3))
            for b, bt, bn in re.findall(r'boundary (\w+)=0: terms (\d+) negative (\d+)', m.group(4)):
                bnd.setdefault(b, [0, 0]); bnd[b][0] += int(bt); bnd[b][1] += int(bn)
        m = re.match(r'POINT (\d+) shard \S+ direct (\S+)', line)
        if m:
            j = int(m.group(1)); d = Fr(m.group(2))
            assert direct.setdefault(j, d) == d, 'direct values differ'
sums = [sum(v[0][j] for v in seen.values()) for j in range(len(direct))]
ok = len(seen) == ntar and all(sums[j] == direct[j] for j in direct)
print(f'slices {len(seen)} of {ntar}; terms {terms} negative {neg}; boundaries', {b: f'terms {x[0]} negative {x[1]}' for b, x in bnd.items()})
print('combine', 'PASS' if ok else 'FAIL', [sums[j] == direct[j] for j in sorted(direct)])
