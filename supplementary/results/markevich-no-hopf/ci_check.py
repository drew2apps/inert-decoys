"""check `markevich-no-hopf` CI (< 3 min, 1 core): python3 -I ci_check.py"""
import sys, os, subprocess, time
H = os.path.dirname(os.path.abspath(__file__)); t0 = time.time()
def run(*a):
    t = time.time(); r = subprocess.run([sys.executable, '-I'] + list(a), cwd=H, capture_output=True, text=True)
    print(r.stdout.strip()); assert r.returncode == 0, r.stderr[-2000:]; print('  [%s %.0fs]' % (a[0], time.time() - t)); return r.stdout
run('sbml_vs_extraction.py')
o = run('symb.py');           assert '"neg": 0, "deg": 48' in o and all('neg %d' % 0 in l for l in o.splitlines() if l.startswith('H'))
o = run('validate.py');       assert '[0, 1, 1, 1, 1, 1, 1, 1, 1]' in o and float(o.split('coefficients:')[1].split()[0]) < 1e-6
sys.path.insert(0, H)
from symb import run as srun; from kpts import kpoint
ks, _ = kpoint('cert_pubtotals_026.json'); out, _ = srun(dict(ks, h_6='0'), verbose=False)
print('A with h_6=0: negative coefficients in H1..H7:', [h['neg'] for h in out['H']]); assert all(h['neg'] == 0 for h in out['H'])
out, _ = srun({}, verbose=False, symbolic=('h_6',))
print('published, h_6 symbolic: negative coefficients in H1..H7:', [h['neg'] for h in out['H']]); assert all(h['neg'] == 0 for h in out['H'])
o = run('locus.py');          assert o.count('[(1, 2, 0, 0, 1)]') == 2
o = run('simcheck.py', '3000')
o = run('controls_exact.py')
print('CI total %.0fs' % (time.time() - t0))
