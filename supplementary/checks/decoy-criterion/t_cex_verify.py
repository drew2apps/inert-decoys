"""CI: re-verify converse_counterexamples.json from x, k and reaction strings only (check `decoy-criterion` parser)."""
import sys, json; sys.path.insert(0,'.')
from checklib import *
def polydiv(num,den):
    num=list(num); q=[Fr(0)]*(len(num)-len(den)+1)
    for k in range(len(q)-1,-1,-1):
        q[k]=num[k+len(den)-1]/den[-1]
        for j,d in enumerate(den): num[k+j]-=q[k]*d
    return q,num[:len(den)-1]
ok=0; R=json.load(open('converse_counterexamples.json'))
for e in R:
    X=e['X']; rx=(NINE_RX if e['net']=='NINE' else NINE_R_RX)+[X+'+Z>'+X+'Z',X+'Z>'+X+'+Z']
    assert rx==e['reactions']; sp=NINE_SP+['Z',X+'Z']; N,Y=parse(sp,rx)
    x=[Fr(t) for t in e['x']]; k=[Fr(t) for t in e['k']]; fl=[]
    for r in range(len(rx)):
        f=k[r]
        for s in range(len(sp)): f*=x[s]**Y[s][r]
        fl.append(f)
    ss=all(sum(N[i][r]*fl[r] for r in range(len(rx)))==0 for i in range(len(sp)))
    core=jac(*parse(NINE_SP,rx[:-2]),fl[:-2],x[:9]); pc=strip(berkowitz(core),3)
    chi=berkowitz(jac(N,Y,fl,x)); m=next(a for a,c in enumerate(chi) if c!=0); w=Fr(e['omega'])
    q,rem=polydiv(chi[m:],[w*w,0,1])
    good=ss and hurwitz_ok(pc) and m==4 and all(t==0 for t in rem) and hurwitz_ok(q) and all(t>0 for t in k+x)
    ok+=good; print(e['net'],X,'omega',w,'core stable',hurwitz_ok(pc),'pair',all(t==0 for t in rem),'others stable',hurwitz_ok(q),'OK' if good else 'FAIL')
print('converse counterexamples verified:',ok,'of',len(R)); sys.exit(0 if ok==len(R) else 1)
