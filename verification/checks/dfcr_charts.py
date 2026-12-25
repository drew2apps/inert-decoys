"""Region-chart positivity for DFC_R (reversible network) in binding-flux variables (recipes/dfcr_charts):
Theorem 33b_R(a) conditions FBZ0 = E*Z0, FBKc = E*K_c, Wz and (R4) N5a; R9s4 = E*s4 is a small condition used as a
smoke test.  N5a has no recorded run: it passes on combine_R alone.

Steps (recipes/dfcr_charts): build_R.py (builder 1, rewritten in b1 = c0+c2, b2 = c1+c3, b3 = c1+c4, b4 = c0+c5,
split by d0 = deg c0 + deg b1 + deg b4) -> runR.py (both region charts per slice; pieces with a negative
coefficient expanded in c0..c5; exact point identity; slice values mod 2^61-1) -> combine_R.py (every slice-case
present, no final negative coefficient, identities hold, slice values add up to the whole condition).
PASS iff combine_R passes and every slice-case record equals the recorded one (expected/dfcr_chart_records.json).
Planted control --plant ctl: the largest coefficient of the smallest slice lowered by 10^30 (must leave negatives).
Estimates (one core): R9s4 5 s; FBZ0 0.3 core-h, 3.3 GB; FBKc 0.2 core-h, 2.0 GB; Wz 3.8 core-h, 13 GB.
usage: python3 -I dfcr_charts.py NAME [--plant ctl]
"""
import sys, os, json, subprocess, shutil
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
from lib import runinfo as RI
name = sys.argv[1]
plant = sys.argv[sys.argv.index('--plant') + 1] if '--plant' in sys.argv else None
R = os.path.join(ROOT, 'recipes', 'dfcr_charts')
work = os.path.join(ROOT, 'out', 'dfcr_charts', name + ('_ctl' if plant else ''))
shutil.rmtree(work, ignore_errors=True); os.makedirs(work)
env = dict(os.environ, RECIPE_WORK=work)
if name == 'Wz':
    env['BUILD_LOWMEM'] = '1'
exp = json.load(open(os.path.join(ROOT, 'expected', 'dfcr_chart_records.json'))).get(name)   # None: no recorded run


def run(*args):
    p = subprocess.run([sys.executable, '-I', os.path.join(R, args[0])] + list(args[1:]), env=env, capture_output=True, text=True)
    return p.returncode, p.stdout, p.stderr


rc, out, err = run('build_R.py', name)
RI.log('build:', out.strip().splitlines()[-1][-160:] if out.strip() else err[-300:])
ok = rc == 0
if plant == 'ctl':
    man = json.load(open(os.path.join(work, 'R_' + name, 'MANIFEST.json')))
    d0 = min(man, key=man.get)
    rc, out, err = run('runR.py', name + 'ctl', d0)
    recs = [json.loads(l) for l in open(os.path.join(work, 'results_R.jsonl'))]
    fn = sum(r['final_neg'] for r in recs)
    RI.log('control slice d0 = %s: final negatives %d' % (d0, fn))
    RI.finish(fn == 0, name=name, plant=plant, final_negatives=fn)
if ok:
    rc, out, err = run('runR.py', name); ok = rc == 0
if ok:
    rc, out, err = run('combine_R.py', name); ok = rc == 0 and 'PASS' in out
    RI.log('combine:', out.strip()[-400:])
recs = [json.loads(l) for l in open(os.path.join(work, 'results_R.jsonl'))] if os.path.exists(os.path.join(work, 'results_R.jsonl')) else []
mism = []
for r in recs if exp else []:
    k = '%d_%s' % (r['d0'], r['case']); e = exp.get(k)
    if e is None or any(r[f] != e[f] for f in e):
        mism.append(k)
ok &= not mism and (exp is None or len(recs) == len(exp))
RI.finish(ok, name=name, slice_cases=len(recs), records_differ=mism, image_terms=sum(r['image'] for r in recs),
          expanded_terms=sum(r['expanded'] for r in recs), final_negatives=sum(r['final_neg'] for r in recs), plant=plant)
