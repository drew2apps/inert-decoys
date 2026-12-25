import json,numpy as np; from fractions import Fraction as Fr; from mklib import *
def kpoint(f):
    d=json.load(open('../../studies/markevich-oscillation-points/'+f)); c=d['crossings'][0]
    t=(Fr(c['lo'])+Fr(c['hi']))/2
    x=np.array([float(Fr(s)) for s in d['x']])
    v=np.array([float((1-t)*Fr(a)+t*Fr(b)) for a,b in zip(d['v0'],d['v1'])])
    k=v/np.prod(x[None,:]**A,-1); return x,k
if __name__=='__main__':
  for f in ['cert_near_026.json','cert_pubtotals_026.json']:
    x,k=kpoint(f); print(f,'resid',np.abs(rhs(x,k)).max(),'tot',totals(x).round(2))
    print(' log10(k/kpub)',np.round(np.log10(k/KPUB),2))
    ev=np.linalg.eigvals(classA(x,k)); print(' top eig',sorted(ev,key=lambda z:-z.real)[:3])
