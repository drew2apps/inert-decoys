#Volume (outer keys x inner box, inner radices from actual degrees) for chosen splits of D4, B2.
import sys,numpy as np
sys.path.insert(0,'../no-hopf-reversible-certificate')
from nhr_core import build_c
nn,ctx,cs,P5,P6,c,_,_=build_c(verbose=False)
c0,c1,c2,c3,c4,c5,c6=cs
D2=c1*c2-c3; D3=c3*D2-c1**2*c4+c1*c5
D4=c4*(D3-c1*c5)-c5*(c2*D2-2*c1*c4)-c5**2+c1*c6*D2
B2=P5*(c2*D2-2*c1*c4+P5+c5)-c1*P6*(c1*c2-2*c3)
names=list(nn)
splits=[['a','b10','c','s','r','u3','v6','x9'],['a','b10','c','s','r','u3'],['a','b10','c','u3','v6','x9'],['a','b10','c','s','r'],
        ['a','c','u3','v6','x9','y12'],['s','r','R1','R2','R3','R4'],['a','b10','c','u3','v6','x9','y12'],['a','c','s','r','u3','v6','x9','y12']]
for nm,P in (('D3',D3),('D4',D4),('B2',B2)):
    A=np.array(P.monoms(),dtype=np.int64); n=len(A); rad=A.max(0)+1
    print(nm,n,'deg',(rad-1).tolist(),flush=True)
    for inner in splits:
        ii=[names.index(v) for v in inner]; box=int(np.prod(rad[ii]))
        outer=[i for i in range(14) if i not in ii and i!=1]
        key=np.zeros(n,dtype=np.int64)
        for i in outer: key=key*16+A[:,i]
        k=len(np.unique(key))
        print(f'   inner {inner}: keys {k} box {box} volume {k*box:.3e} waste {k*box/n:.0f}',flush=True)
