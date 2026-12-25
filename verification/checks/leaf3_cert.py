"""Prop. B.10 of paper I for DFC_R, the leaf (III) inequality: with
y = D2h (x - z), Qh(y) := D2h^4 W1h(z + y/D2h) = sum_k Qh_k y^k and every Qh_k >= 0 wherever the gate T1 >= 0.
  Qh4 = R1_1; Qh0 = H3h N3 (identities and coefficient signs: task facts);
  N3 >= 0 where V3 >= 0: certificate 2 N3 = S V3 + S0 (certs/dfcr/leaf3/n3_V3.json); where V3 <= 0 and T1 >= 0 by the
      convexity argument, which uses R1_2^2 R1e(z1) = -H3(R1) and H3(R1) >= 0 coefficientwise (task facts);
  Qh3, Qh2, Qh1 >= 0 where T1 >= 0: certificates M Qh_k = S T1 + S0 (qh3_T1, qh2_T1, qh1_T1.json).
Each certificate task: the polynomials are rebuilt from the 12 reactions (checks/leaf3/build.py, principal minors,
own code), S0 = M T - S g is formed slice by slice in deg_c0 and must have no negative coefficient (certchk.py), and
the identity is checked mod 3 random 61-bit primes at 4 points each against an independent characteristic polynomial
by Hessenberg reduction mod p (modchk.py; probability of a false pass below 1e-39).
usage: python3 -I leaf3_cert.py facts | N3 | Qh3 | Qh2 | Qh1 [--plant target|Sx|Sdrop|gate|Wsign|R1tamper]
Planted controls (must FAIL): target (T lowered by 1e9 at one monomial), Sx (one S coefficient x 1e6), Sdrop (largest S
term dropped), gate (a negative gate monomial made positive), Wsign (wrong statement), R1tamper (builder error)."""
import sys, os, subprocess
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
from lib import runinfo as RI
D = os.path.join(ROOT, 'checks', 'leaf3'); CERT = os.path.join(ROOT, 'certs', 'dfcr', 'leaf3')
a = sys.argv[1:]; task = a[0]; plant = a[a.index('--plant') + 1] if '--plant' in a else None
FILES = {'N3': 'n3_V3.json', 'Qh3': 'qh3_T1.json', 'Qh2': 'qh2_T1.json', 'Qh1': 'qh1_T1.json'}
EXP = {'N3': 78625, 'Qh3': 40293, 'Qh2': 487562, 'Qh1': 6426951}


def run(script, *args):
    p = subprocess.run([sys.executable, '-I', '-B', os.path.join(D, script)] + list(args), capture_output=True, text=True)
    RI.log('$ %s %s (exit %d)' % (script, ' '.join(args), p.returncode)); RI.log(p.stdout.strip()[-2500:])
    if p.returncode: RI.log(p.stderr.strip()[-1200:])
    return p.returncode, p.stdout


if task == 'facts':
    rc, out = run('facts.py')
    import re
    rows = {m.group(1): (int(m.group(2)), int(m.group(3)), m.group(4)) for m in
            re.finditer(r'^(\S+)\s+terms\s+(\d+)\s+neg (\d+)\s+zero-poly (\w+)', out, re.M)}
    want = {'R1_1': 2, 'R1_2': 34, 'D2hat': 19, 'H3(R1)': 104450, 'H3hat': 49380}   # used by the chain: >= 0, nonzero
    good = {k: rows.get(k, (0, 1, 'True'))[0] == n and rows[k][1] == 0 and rows[k][2] == 'False' for k, n in want.items()}
    ok = rc == 0 and all(good.values()) and 'R1_2^2 R1e(z1) == -H3(R1): True' in out and 'r_1..r_6 affine in c2: True' in out \
        and 'R1_1 = hE + hME' in out
    RI.finish(ok, task=task, facts=good)
else:
    f = os.path.join(CERT, FILES[task])
    rc, out = run('certchk.py', f, '0', plant or '')
    ok = rc == 0 and 'RESULT OK' in out and ('S0 terms %d negative 0' % EXP[task]) in out
    rc2, out2 = run('modchk.py', f, '3', '4', '20261224', *(['symtamper'] if plant == 'R1tamper' else []))
    ok &= rc2 == 0 and 'mismatches 0' in out2 and 'RESULT OK' in out2
    RI.finish(ok, task=task, plant=plant, S0_terms_expected=EXP[task])
