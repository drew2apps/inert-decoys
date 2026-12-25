#Cost model for a two-level scheme (outer sparse keys, inner Kronecker box).
import sys,time,itertools,numpy as np
sys.path.insert(0,'../no-hopf-reversible-certificate')
from nhr_core import build_c
nn,ctx,cs,P5,P6,c,_,_=build_c(verbose=False)
c0,c1,c2,c3,c4,c5,c6=cs; N5=P5-c5
D2=c1*c2-c3; D3=c3*D2-c1**2*c4+c1*c5
D4=c4*(D3-c1*c5)-c5*(c2*D2-2*c1*c4)-c5**2+c1*c6*D2
B2=P5*(c2*D2-2*c1*c4+P5+c5)-c1*P6*(c1*c2-2*c3)
def arr(P):
    return np.array(P.monoms(),dtype=np.int8)
W=np.array([1,1,1,1,0,0,1,1,1,1,0,0,0,0])
for nm,P in (('D3',D3),('B2',B2),('D4',D4)):
    t=time.time(); A=arr(P); print(nm,A.shape,'deg',A.max(0).tolist(),round(time.time()-t,1),flush=True)
    names=list(nn)
    for V in (['s','r','R1','R2','R3','R4'],['R1','R2','R3','R4'],['s','r','R1','R2','R3','R4','y12'],['R1','R2','R3','R4','y12','x9'],['s','r','R1','R2','R3','R4','y12','x9','v6'],['s','r','R1','R2','R3','R4','b10','y12']):
        vi=[names.index(v) for v in V]; ki=[i for i in range(14) if i not in vi and i!=1]
        box=int(np.prod([A[:,i].max()+1 for i in ki]))
        keys=len(np.unique(A[:,vi],axis=0))
        print('  V',V,'keys',keys,'box',box,'vol',keys*box,'waste',round(keys*box/len(A),1),flush=True)
