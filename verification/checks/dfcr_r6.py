"""r Hurwitz on R0^R for DFC_R (Thm. B.11, first item): Delta5(r) > 0 on {r6 > 0}.  recipes/dfcr_r6/run_r6.py: Delta5(r)
in binding-flux variables (1,416,470 terms), 10 d0-slices, r6 chart hMppF = (A0 + w)/C1, chart image 11,979,168 terms;
every chart monomial whose coefficient has a negative entry is dominated on the cone c2..c5 >= 0 or expanded in c0..c5
(13,574 expanded terms); no negative coefficient remains.  PASS iff every slice record equals the recorded one
(expected/dfcr_r6_records.json) and no final negative coefficient remains.
Estimates: about 10 minutes, 2.5 GB with BUCKETS=4 (the default here).  --slices 12,11,3 runs the three smallest
slices only (about 15 s, 1.4 GB; a smoke test, not the statement).
Planted control --plant ctl: the largest coefficient of the smallest slice lowered by 10^30: must FAIL.
usage: python3 -I dfcr_r6.py [--slices D0,...] [--plant ctl]"""
import sys, os, json, subprocess
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
from lib import runinfo as RI
plant = '--plant' in sys.argv
sl = sys.argv[sys.argv.index('--slices') + 1] if '--slices' in sys.argv else None
W = os.path.join(ROOT, 'out', 'dfcr_r6'); os.makedirs(W, exist_ok=True)
out = os.path.join(W, 'records%s.jsonl' % ('_ctl' if plant else (('_' + sl.replace(',', '_')) if sl else '')))
if os.path.exists(out):
    os.remove(out)
args = [sys.executable, '-I', os.path.join(ROOT, 'recipes', 'dfcr_r6', 'run_r6.py'), out] + ([sl] if sl else []) + (['--plant'] if plant else [])
p = subprocess.run(args, env=dict(os.environ, BUCKETS=os.environ.get('BUCKETS', '4')), capture_output=True, text=True)
RI.log(p.stdout.strip()[-2000:], p.stderr.strip()[-500:])
recs = [json.loads(l) for l in open(out)] if os.path.exists(out) else []
fn = sum(r['final_neg'] for r in recs)
if plant:
    RI.finish(p.returncode == 0 and recs and fn == 0, plant='ctl', final_negatives=fn)
exp = json.load(open(os.path.join(ROOT, 'expected', 'dfcr_r6_records.json')))
want = set(sl.split(',')) if sl else set(exp)
bad = [r['d0'] for r in recs if any(r[k] != exp[str(r['d0'])][k] for k in exp[str(r['d0'])])]
ok = p.returncode == 0 and not bad and {str(r['d0']) for r in recs} == want and fn == 0
RI.finish(ok, slices=len(recs), image_terms=sum(r['image'] for r in recs), expanded=sum(r['expanded_terms'] for r in recs),
          final_negatives=fn, records_differ=bad, smoke=bool(sl))
