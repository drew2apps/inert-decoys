#Per-variable degree ranges of T on NINE_R chart, slice by b4; also R-pattern counts.
import sys,os,time,resource,collections
sys.path.insert(0,'../no-hopf-reversible-certificate')
from nhr_core import build_c
nn,ctx,cs,P5,P6,c,_,_=build_c(verbose=False)
c0,c1,c2,c3,c4,c5,c6=cs
N5=P5-c5
D2=c1*c2-c3; D3=c3*D2-c1**2*c4+c1*c5
D4=c4*(D3-c1*c5)-c5*(c2*D2-2*c1*c4)-c5**2+c1*c6*D2
B1=c3*D3-c1*c5*D2+c1**3*c6
B2=P5*(c2*D2-2*c1*c4+P5+c5)-c1*P6*(c1*c2-2*c3)
iv=1; g=ctx.gens()[iv]
def slices(P):
    out=[]
    while not P.is_zero():
        P0=P.subs({'b4':0}); out.append(P0); q,r=divmod(P-P0,g); P=q
    return out
FA=[(1,slices(P5),slices(D4)),(-1,slices(P6),slices(B1)),(-1,slices(N5),slices(B2))]
for nm,P in (('D4',D4),('B1',B1),('B2',B2),('P5',P5),('P6',P6),('N5',N5)):
    print(nm,len(P),[max(m[i] for m in P.monoms()) for i in range(14)],flush=True)
del D4,B1,B2
mx=[0]*14; mn=[99]*14
Rpat=collections.Counter(); tot=0
for j in range(10):
    Tj=ctx.from_dict({})
    for sg,f,h in FA:
        for i in range(len(f)):
            if 0<=j-i<len(h): Tj+=sg*f[i]*h[j-i]
    if Tj.is_zero(): continue
    M=Tj.monoms()
    for m in M:
        for i in range(14):
            if m[i]>mx[i]: mx[i]=m[i]
            if m[i]<mn[i]: mn[i]=m[i]
    tot+=len(M)
    print('slice',j,len(M),'max',mx,time.time(),resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB',flush=True)
    del Tj,M
print('T total',tot,'min',mn,'max',mx)
