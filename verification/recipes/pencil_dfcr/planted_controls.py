# Planted controls for the sliced pencil run (pencil_sliced.py + combine_slices.py), on DFC (54 slices, ~2 min each).
# Each control must make combine_slices.py report FAIL; the unplanted run must PASS.
#   none  : unmodified run                                  -> PASS
#   exp   : one monomial of the Delta5 expansion with the wrong sign (q1^3 q6^2)   -> FAIL (point check)
#   chart : region condition dropped (Bf = z, so r6 > 0 is not enforced)          -> FAIL (negatives)
#   drop  : one slice record removed from the unplanted log                         -> FAIL (count and point check)
#   neg   : one slice record edited to "negative 1"                                 -> FAIL (negatives)
# Runs use one worker in claim mode (SHARD=0/2, CLAIMDIR) so that it prints the independent direct values.
import os, sys, subprocess, tempfile, shutil, re
HERE = os.path.dirname(os.path.abspath(__file__))
COMBINE = os.path.join(HERE, 'combine_slices.py')
src = open(os.path.join(HERE, 'pencil_sliced.py')).read()
PATCH = {'exp': ("EXP = {k: sp.Poly(sp.expand(Hsym(k).det()), *qs).as_dict() for k in (3, 4, 5)}\n",
                 "_k = (0, 3, 0, 0, 0, 0, 2); EXP[5][_k] = -EXP[5][_k]; print('PLANT exp', flush=True)\n"),
         'chart': ("Bf = Kg + z; C = g * hMp * tau\n", "Bf = z; print('PLANT chart', flush=True)\n")}
def run(tag, tmp):
    s = src
    if tag in PATCH:
        anchor, add = PATCH[tag]; assert s.count(anchor) == 1; s = s.replace(anchor, anchor + add)
    open(os.path.join(tmp, 'p.py'), 'w').write(s)
    shutil.copy(os.path.join(HERE, 'DFC_ME.json'), tmp)
    log = os.path.join(tmp, tag + '.log')
    with open(log, 'w') as fh:
        subprocess.run([sys.executable, '-I', 'p.py', 'DFC', 'ME', 'a,b'], cwd=tmp, stdout=fh, stderr=subprocess.STDOUT,
                       env={**os.environ, 'STEP1': '0', 'GROUP': '1', 'SHARD': '0/2', 'CLAIMDIR': os.path.join(tmp, 'claims_' + tag)}, check=True)
    return log
def combine(log, expect=54):
    out = subprocess.run([sys.executable, '-I', COMBINE, '--expect', str(expect), log], capture_output=True, text=True).stdout
    return out.strip().splitlines()[-1]
tmp = tempfile.mkdtemp(); ok = True
base = run('none', tmp); res = {'none': combine(base)}
for tag in ('exp', 'chart'): res[tag] = combine(run(tag, tmp))
lines = open(base).read().splitlines(keepends=True)
first = next(i for i, l in enumerate(lines) if l.startswith('slice '))
open(os.path.join(tmp, 'drop.log'), 'w').writelines(lines[:first] + lines[first + 1:]); res['drop'] = combine(os.path.join(tmp, 'drop.log'))
lines2 = list(lines); lines2[first] = re.sub(r'negative 0 ', 'negative 1 ', lines2[first], count=1)
open(os.path.join(tmp, 'neg.log'), 'w').writelines(lines2); res['neg'] = combine(os.path.join(tmp, 'neg.log'))
for tag, last in res.items():
    want = 'PASS' if tag == 'none' else 'FAIL'
    good = last.startswith(want); ok &= good
    print(f'{tag:6s} {last}   ->', 'as required' if good else 'NOT AS REQUIRED')
shutil.rmtree(tmp)
print('PLANTED CONTROLS OK' if ok else 'PLANTED CONTROLS FAILED'); sys.exit(0 if ok else 1)
