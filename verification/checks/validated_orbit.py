"""Theorem "orbit": a validated attracting periodic orbit of the slow-decoy example at eps = 1/100 (decoy on MpE).

One uninterrupted run (no checkpoint is read): orbit_num.py computes a numerical orbit (floating point, not trusted by the proof);
vorbit_hp.py then proves, in 160-bit ball arithmetic (Arb), that the Poincare map of a section maps a disc of radius
1e-12 into itself and is a contraction (C <= 4.408e-194), over 28 phases of a tube around the orbit, and encloses the
period in [9146.186204, 9146.781643].  About 26 minutes on one core.
  --full     the certificate (must print "P(B) in B: True" and "contraction: True")
  --partial  phases 0 and 1 only (about 3 minutes after the numerical orbit): exercises the code path, proves nothing
Planted control --plant kon: k_on x (1 + 1e-6) in the certified vector field (must fail; about 5-20 minutes).
"""
import sys, os, subprocess, re
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
from lib import runinfo as RI
D = os.path.join(ROOT, 'checks', 'orbit'); OUT = os.path.join(ROOT, 'out', 'orbit'); os.makedirs(OUT, exist_ok=True)
a = sys.argv[1:]
plant = a[a.index('--plant') + 1] if '--plant' in a else None
env = dict(os.environ, DTOL_LATE='1e-30', DREL='0.1', DT_LATE_T='7051', DT_LATE_END='7700', TLIM='1e9', ORBIT_DATA=OUT)
script = os.path.join(D, 'vorbit_hp.py')
if plant == 'kon':
    s = open(script).read().replace('KON, KOFF, ZT = arb(1)/148, ', 'KON, KOFF, ZT = arb(1)/148*(1 + arb(1)/10**6), ')
    assert '10**6' in s
    script = os.path.join(OUT, 'vorbit_hp_planted.py'); open(script, 'w').write(s)
    import shutil
    for f in ('hptaylor.py', 'fastsys.py'):
        shutil.copy(os.path.join(D, f), OUT)
if not os.path.exists(os.path.join(OUT, 'orbit_0.01.npz')):
    p = subprocess.run([sys.executable, '-I', os.path.join(D, 'orbit_num.py'), '0.01'], env=env, capture_output=True, text=True)
    RI.log('numerical orbit:', p.stdout.strip()[-200:], p.stderr.strip()[-300:])
if '--partial' in a:
    env['KSTOP'] = '1'; env['TAG'] = '_partial'
p = subprocess.run([sys.executable, '-I', script, '0.01', '1e-12', '0.95', 'fresh'], env=env, capture_output=True, text=True)
out = p.stdout
for l in out.splitlines():
    if re.search(r'phase \d+ done|RETURN|Lipschitz|period in|CERTIFIED|KSTOP', l):
        RI.log(l.strip()[:200])
if '--partial' in a:
    ok = p.returncode == 0 and 'KSTOP: stopped after phase 1' in out
else:
    ok = p.returncode == 0 and 'P(B) in B: True' in out and 'contraction: True' in out
RI.log('exit code', p.returncode, p.stderr.strip()[-300:])
RI.finish(ok, mode='partial' if '--partial' in a else 'full', plant=plant)
