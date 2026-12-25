"""MANIFEST.json: every listed file exists and has the recorded SHA-256 and size, and every file of the package (code
included; not out/ and __pycache__) is listed.  Files marked "regenerated" are checked only if a run has written them.
Planted control --plant tamper: the recorded hash of one code file is replaced (as if the file had been edited): must
FAIL.  usage: python3 -I manifest_check.py [--plant tamper]"""
import sys, os, json, hashlib
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
from lib import runinfo as RI
plant = sys.argv[sys.argv.index('--plant') + 1] if '--plant' in sys.argv else None
M = json.load(open(os.path.join(ROOT, 'MANIFEST.json')))['files']
if plant == 'tamper':
    e = next(e for e in M if e['path'] == 'checks/design_lyapunov.py'); e['sha256'] = hashlib.sha256(b'edited').hexdigest()


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''): h.update(b)
    return h.hexdigest()


bad, missing, regen = [], [], 0
listed = set()
for e in M:
    if e['path'].startswith('generated: '):
        p = os.path.join(ROOT, 'out', 'tmp', e['path'].split('/')[-1])
        if os.path.exists(p):
            regen += 1
            if sha(p) != e['sha256']: bad.append(e['path'])
        continue
    listed.add(e['path'])
    p = os.path.join(ROOT, e['path'])
    if not os.path.exists(p):
        missing.append(e['path']); continue
    if os.path.getsize(p) != e['bytes'] or sha(p) != e['sha256']:
        bad.append(e['path'])
unlisted = []
for d, ds, fs in os.walk(ROOT):
    ds[:] = [x for x in ds if x not in ('out', '__pycache__')]
    for f in fs:
        rel = os.path.relpath(os.path.join(d, f), ROOT)
        if rel != 'MANIFEST.json' and rel not in listed:
            unlisted.append(rel)
RI.log('%d files listed, %d regenerated files present; mismatched %d, missing %d, unlisted %d' %
       (len(listed), regen, len(bad), len(missing), len(unlisted)))
for x in (bad + missing + unlisted)[:20]:
    RI.log('  ', x)
RI.finish(not bad and not missing and not unlisted, listed=len(listed), mismatched=bad[:20], missing=missing[:20],
          unlisted=unlisted[:20], plant=plant)
