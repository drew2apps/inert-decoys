import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json, sys
from fractions import Fraction as Fr
from glib import *
d = json.load(open(os.path.join(ROOT, 'checks/sign-lemmas-and-witnesses/nsite3_nofire_saddle.json')))
S, rx = network('nsite3'); assert S == d['species']
N, Y = thmD.mats(S, rx)
x = [Fr(e) for e in d['x']]; v = [Fr(e) for e in d['v']]
a = analyse(S, N, Y, x, v)
print('cl', a['cl'], 'p0', a['p0'], 'saddle', a['saddle'])
for X, e in a['per'].items(): print(X, 'r0>0' if e['r0'] > 0 else 'r0<=0', 'W', float(e['W']), 'thmD', e['thmD'], 'FIRES', e['fires'], e['w'])
