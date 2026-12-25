"""check `decoy-criterion` Lean certificates: two converse counterexamples (stable core state + one inert binder -> exact +-i w), using
the study's `check` (copied verbatim) but data built by check `decoy-criterion`'s own parser; plus network-identity pins and forgeries."""
import sys, json, re; sys.path.insert(0,'.')
from checklib import *
from math import lcm
src=open('../../results/decoy-criterion/HopfWitness.lean').read()
head=src[:src.index('/-- NINE + (Mpp')]
def data(rec):
    X=rec['X']; rx=(NINE_RX if rec['net']=='NINE' else NINE_R_RX)+[X+'+Z>'+X+'Z',X+'Z>'+X+'+Z']
    sp=NINE_SP+['Z',X+'Z']; N,Y=parse(sp,rx); Yt=[[Y[s][r] for s in range(len(sp))] for r in range(len(rx))]
    x=[Fr(t) for t in rec['x']]; k=[Fr(t) for t in rec['k']]
    fl=[]
    for r in range(len(rx)):
        f=k[r]
        for s in range(len(sp)): f*=x[s]**Yt[r][s]
        fl.append(f)
    v=[sum(N[i][r]*fl[r] for r in range(len(rx))) for i in range(len(sp))]; assert all(t==0 for t in v)
    J=jac(N,Y,fl,x); w=Fr(rec['omega']); n=len(sp)
    # real eigvector of J^2 + w^2 via sympy nullspace
    import sympy as S
    M=S.Matrix(n,n,lambda i,j: S.Rational(sum(J[i][a]*J[a][j] for a in range(n)).numerator,sum(J[i][a]*J[a][j] for a in range(n)).denominator)+(S.Rational(w.numerator**2,w.denominator**2) if i==j else 0))
    ns=M.nullspace(); assert len(ns)>=2
    u=[Fr(int(S.fraction(t)[0]),int(S.fraction(t)[1])) for t in ns[0]]
    vv=[-sum(J[i][j]*u[j] for j in range(n))/w for i in range(n)]
    ut=[a/xj for a,xj in zip(u,x)]; vt=[a/xj for a,xj in zip(vv,x)]
    L1=lcm(*[f.denominator for f in fl]); L2=lcm(*[e.denominator for e in x]); L3=lcm(*[e.denominator for e in ut+vt])
    return dict(N=N,Yt=Yt,FL=[int(f*L1) for f in fl],L1=L1,XA=[int(e*L2) for e in x],L2=L2,wn=w.numerator,wd=w.denominator,
                UT=[int(e*L3) for e in ut],VT=[int(e*L3) for e in vt])
L=lambda xs:'['+', '.join(str(e) for e in xs)+']'
LL=lambda M:'['+', '.join(L(r) for r in M)+']'
def cert(nm,d):
    return ('def %s : Cert where\n  N := %s\n  Yt := %s\n  FL := %s\n  L1 := %d\n  XA := %s\n  L2 := %d\n  wn := %d\n  wd := %d\n  UT := %s\n  VT := %s\n'
            %(nm,LL(d['N']),LL(d['Yt']),L(d['FL']),d['L1'],L(d['XA']),d['L2'],d['wn'],d['wd'],L(d['UT']),L(d['VT'])))
recs=json.load(open('converse_counterexamples.json'))
pick=[recs[0],[r for r in recs if r['net']=='NINE_R'][-1]]
out=[head.replace('namespace QDecoy','namespace DecoyCheck'),'/-! check `decoy-criterion`: core states below are exactly Hurwitz-stable (checked in Python, not in Lean); the binder creates +-i w. -/']
names=[]
for j,rec in enumerate(pick):
    d=data(rec); nm='cex_%s_%s'%(rec['net'],rec['X']); names.append(nm)
    out.append(cert(nm,d)); out.append('theorem %s_ok : check %s = true := by decide +kernel\n'%(nm,nm))
    # pin the network: N and Yt literals equal the reaction-built ones (independent check typed reaction strings in checklib)
    out.append('theorem %s_net : %s.N = %s ∧ %s.Yt = %s := by decide\n'%(nm,nm,LL(d['N']),nm,LL(d['Yt'])))
    if j==0:
        forg=[('swapUV',dict(UT=d['VT'],VT=d['UT'])),('negw',dict(wn=-d['wn'])),('fl_binder',dict(FL=d['FL'][:-2]+[2*d['FL'][-2],2*d['FL'][-1]])),
              ('empty',dict(N=[],Yt=[],FL=[],XA=[],UT=[],VT=[])),('dropZ',dict(UT=d['UT'][:-1],VT=d['VT'][:-1])),
              ('w2',dict(wn=2*d['wn']))]
        for tag,ch in forg:
            out.append(cert('%s_forged_%s'%(nm,tag),{**d,**ch}))
            out.append('theorem %s_forged_%s_refused : check %s_forged_%s = false := by decide +kernel\n'%(nm,tag,nm,tag))
out.append('end DecoyCheck\n'); out+=['#print axioms DecoyCheck.%s_ok'%nm for nm in names]
open('lean/CheckConverse.lean','w').write('\n'.join(out))
print('written',names)
