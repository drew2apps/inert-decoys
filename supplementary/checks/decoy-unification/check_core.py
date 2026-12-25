import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import mpmath as mp
from check_lib import *
W = json.load(open(sys.argv[1])); mp.mp.dps=50
DFC = [({'M0':1,'E':1},{'M0E':1},'bE0'), ({'M0E':1},{'M1':1,'E':1},'cE0'),({'M1':1,'E':1},{'M1E':1},'bE1'), ({'M1E':1},{'M2':1,'E':1},'cE1'),
       ({'M2':1,'F':1},{'M2F':1},'bF2'), ({'M2F':1},{'M1':1,'F':1},'cF2'),({'M1':1,'F':1},{'M1F':1},'bF1'), ({'M1F':1},{'M0':1,'F':1},'cF1')]
sps = species(DFC); x = {k: Fr(W['state'][k]) for k in sps}; v = {k: Fr(W['fluxes'][k]) for k in [r[2] for r in DFC]}
print('core steady:', is_steady(DFC, sps, v))
J = jacobian(DFC, sps, x, v); p = cpoly(J)[3:]; k = sps.index('M2')
r = cpoly(submat(J, [i for i in range(9) if i != k]))[2:]
print('p0 =', p[0], ' matches JSON:', p[0] == Fr(W['core_p0']), ' r0 =', r[0], ' matches:', r[0] == Fr(W['core_r0']))
rp = mp.polyroots([mp.mpf(c.numerator)/c.denominator for c in p[::-1]], maxsteps=500, extraprec=500)
rr = mp.polyroots([mp.mpf(c.numerator)/c.denominator for c in r[::-1]], maxsteps=500, extraprec=500)
print('nR(p) =', sum(1 for z in rp if mp.re(z) > 0), ' nR(r) =', sum(1 for z in rr if mp.re(z) > 0))
