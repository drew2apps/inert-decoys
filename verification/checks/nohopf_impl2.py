"""Thm 2.1, second implementation (checks/nohopf/impl2, run in one process): an own model of DFC_R from the 12 reactions
(Jacobian in Vassena's 16 partial-derivative symbols, compared with the printed matrix; (MA1), (MA2) derived), the
reduced characteristic polynomial from an own 6 x 6 reduction (sympy DomainMatrix), the chart in an own variable
order, then T expanded slice by slice in the variable sigma (= s), R = 2T - S formed in full on every slice with the
certificate rows (certs/nohopf/T_squares.json): no negative coefficient, and a positive term free of R1..R4.
Estimates: about 5 minutes, 3 GB.  usage: python3 -I nohopf_impl2.py"""
import sys, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
from lib import runinfo as RI
D = os.path.join(ROOT, 'checks', 'nohopf', 'impl2')
g = {'__name__': 'impl2', 'SLICE_VAR': 's', 'CERT_PATH': os.path.join(ROOT, 'certs', 'nohopf', 'T_squares.json')}
for f in ('check_model.py', 'check_charpoly.py', 'check_T.py'):
    RI.log('running', f)
    exec(compile(open(os.path.join(D, f)).read(), f, 'exec'), g)
RI.finish(bool(g.get('IMPL2_OK')))
