"""Re-verify study artefacts with check `decoy-criterion` code: (1) N/Yt literals of the 14 Lean certificates equal the extended networks
built from check `decoy-criterion`'s reaction strings; (2) the 14 witness JSONs: steady state, (l^2+w^2) | chi, other roots stable,
transversality; (3) double_zero_example.json from reactions."""
import sys, json, re; sys.path.insert(0,'.')
from checklib import *
D='../../results/decoy-criterion/'
src=open(D+'HopfWitness.lean').read()
blocks=re.findall(r'def (w_(NINE_R|NINE)_(\w+?)) : Cert where\n  N := (.*)\n  Yt := (.*)\n',src)
ok=0
for nm,net,X,Ns,Ys in blocks:
    if 'forged' in nm: continue
    rx=(NINE_RX if net=='NINE' else NINE_R_RX)+[X+'+Z>'+X+'Z',X+'Z>'+X+'+Z']; sp=NINE_SP+['Z',X+'Z']
    N,Y=parse(sp,rx); Yt=[[Y[s][r] for s in range(len(sp))] for r in range(len(rx))]
    same=(json.loads(Ns)==N and json.loads(Ys)==Yt); ok+=same
    if not same: print('MISMATCH',nm)
print('Lean N/Yt literals equal independent reaction build:',ok,'of 14')
def polydiv(num,den):
    num=list(num); q=[Fr(0)]*(len(num)-len(den)+1)
    for k in range(len(q)-1,-1,-1):
        q[k]=num[k+len(den)-1]/den[-1]
        for j,d in enumerate(den): num[k+j]-=q[k]*d
    return q,num[:len(den)-1]
good=0
for net in ('NINE','NINE_R'):
    W=json.load(open(D+'witness_%s.json'%net))
    for X,w in W.items():
        if not w: continue
        rx=(NINE_RX if net=='NINE' else NINE_R_RX)+[X+'+Z>'+X+'Z',X+'Z>'+X+'+Z']; sp=NINE_SP+['Z',X+'Z']
        assert [a+'>'+b for a,b in w['reactions']]==rx
        N,Y=parse(sp,rx); x=[Fr(t) for t in w['x']]; k=[Fr(t) for t in w['k']]
        fl=[k[r]*eval('1') for r in range(len(rx))]
        for r in range(len(rx)):
            for s in range(len(sp)): fl[r]*=x[s]**Y[s][r]
        ss=all(sum(N[i][r]*fl[r] for r in range(len(rx)))==0 for i in range(len(sp)))
        J=jac(N,Y,fl,x); chi=berkowitz(J); m=next(a for a,c in enumerate(chi) if c!=0)
        om=Fr(w['omega']); q,rem=polydiv(chi[m:],[om*om,0,1])
        core=jac(*parse(NINE_SP,rx[:-2]),fl[:-2],x[:9]); pc=strip(berkowitz(core),3)
        i=NINE_SP.index(X); rc=strip(berkowitz(minor(core,i)),2)
        res=(ss and m==4 and all(t==0 for t in rem) and hurwitz_ok(q))
        good+=res
        print(net,X,'ss',ss,'zeros',m,'div',all(t==0 for t in rem),'others stable',hurwitz_ok(q),
              'core stable',hurwitz_ok(pc),'a6>0',pc[0]>0,'r0>0',rc[0]>0)
print('lane witnesses re-verified:',good,'of 14')
E=json.load(open(D+'double_zero_example.json'))
sp=E['species']; rx=[a+'>'+b for a,b in E['reactions']]; assert rx==NINE_RX+['MpE+Z>MpEZ','MpEZ>MpE+Z']
N,Y=parse(sp,rx); x=[Fr(t) for t in E['x']]; k=[Fr(t) for t in E['k']]
fl=[]
for r in range(len(rx)):
    f=k[r]
    for s in range(len(sp)): f*=x[s]**Y[s][r]
    fl.append(f)
print('example: steady state',all(sum(N[i][r]*fl[r] for r in range(len(rx)))==0 for i in range(len(sp))))
chi=berkowitz(jac(N,Y,fl,x)); m=next(a for a,c in enumerate(chi) if c!=0)
core=jac(*parse(NINE_SP,NINE_RX),fl[:8],x[:9]); pc=strip(berkowitz(core),3); rc=strip(berkowitz(minor(core,6)),2)
Wv=pc[1]*rc[0]-pc[0]*rc[1]
print('example: zero multiplicity',m,' others stable (exact Routh)',hurwitz_ok(chi[m:]),' p0',pc[0],' r0',rc[0],' W',Wv,
      ' alpha0',pc[0]**2/Wv,' beta0',-pc[0]*rc[0]/Wv, ' alpha=kon z',k[8]*x[9],' beta=kon x+koff',k[8]*x[6]+k[9],
      ' core saddle',pc[0]<0)
