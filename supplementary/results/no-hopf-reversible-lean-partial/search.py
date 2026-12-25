#Search the inner/outer variable split minimizing total Kronecker volume (keys x inner box) for D4, B2.
import sys,itertools,numpy as np,time
sys.path.insert(0,'../no-hopf-reversible-certificate')
from nhr_core import build_c
nn,ctx,cs,P5,P6,c,_,_=build_c(verbose=False)
c0,c1,c2,c3,c4,c5,c6=cs
D2=c1*c2-c3; D3=c3*D2-c1**2*c4+c1*c5
D4=c4*(D3-c1*c5)-c5*(c2*D2-2*c1*c4)-c5**2+c1*c6*D2
B2=P5*(c2*D2-2*c1*c4+P5+c5)-c1*P6*(c1*c2-2*c3)
cand=[0,2,3,4,5,6,7,8,9,10,11,12,13]  # b4 (1) always dropped
for nm,P in (('D4',D4),('B2',B2)):
    A=np.array(P.monoms(),dtype=np.int64); n=len(A)
    rad=A.max(0)+1
    best=[]
    for r in range(3,9):
        for inner in itertools.combinations(cand,r):
            box=int(np.prod(rad[list(inner)]))
            if box>4_000_000 or box<2000: continue
            outer=[i for i in range(14) if i not in inner and i!=1]
            # number of distinct outer keys
            key=np.zeros(n,dtype=np.int64)
            for i in outer: key=key*16+A[:,i]
            k=len(np.unique(key))
            best.append((k*box,k,box,[nn[i] for i in inner]))
    best.sort()
    print(nm,n,'terms; best splits (volume slots, keys, box, inner):')
    for b in best[:8]: print('  ',b)
