"""Every file has the SHA-256 recorded in MANIFEST.sha256 and no file is unlisted (runs' out/ folders excepted)."""
import hashlib, os, sys
ROOT = os.path.dirname(os.path.abspath(__file__)); os.chdir(ROOT)
want = {l[66:].rstrip('\n'): l[:64] for l in open('MANIFEST.sha256', encoding='utf-8')}
have = {}
for d, ds, fs in os.walk('.'):
    ds[:] = [x for x in ds if x not in ('.git', '__pycache__', 'out', '.lake')]
    for f in fs:
        p = os.path.relpath(os.path.join(d, f), '.')
        if p != 'MANIFEST.sha256': have[p] = hashlib.sha256(open(p, 'rb').read()).hexdigest()
bad = sorted(p for p in set(want) | set(have) if want.get(p) != have.get(p))
print('%d files listed, %d wrong, missing or unlisted' % (len(want), len(bad)))
for p in bad[:20]: print('  ', p)
sys.exit(bool(bad))
