"""Hunt a network-level a=0 counterexample: J_XX=0, saddle, r0<=0, ray hypotheses (A>0, Delta2(t)>0 t>0), X fires.
Float screen, then exact confirmation with rational (v,h)."""
import sys, random, numpy as np, sympy as sp, time, json
src=open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'azero_search.py')).read().split("out={")[0]
src=src.replace("src=open(__file__.replace('azero_search.py','net_test.py')).read()","src=open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'net_test.py')).read()")
sys.argv=[sys.argv[0],sys.argv[1],'0']; exec(src)
rng=np.random.default_rng(int(sys.argv[1])); U=np.exp(np.linspace(-20,20,4001))
def cubic(Jm,k): co=np.poly(Jm); return co[1:4] if k==0 else co[1:len(co)-k]
def ffire(P,Rr):
    P2,P1,P0=P;R2,R1,R0=Rr
    Q=(P0-P2*U)*(R0-R2*U)+U*(P1-U)*(R1-U); L=(P1-U)*(R0-R2*U)-(P0-P2*U)*(R1-U)
    return np.any((Q<0)&(L>0))
def fray(P,Rr):
    a=P[0]-Rr[0]; b=P[1]-Rr[1]; c=P[2]-Rr[2]
    ts=np.exp(np.linspace(-15,15,3001)); A=Rr[0]+a*ts; D=A*(Rr[1]+b*ts)-(Rr[2]+c*ts)
    return (A>0).all() and (D>0).all() and a*b>=-1e-12
found=[]; T=time.time(); cand=0
while time.time()-T<400 and len(found)<3:
    g=gen()
    if g is None: continue
    n,c,rx,N,Y=g
    K=N.nullspace(); v0=pos_flux(N)
    if v0 is None: continue
    Kf=np.array([[float(x) for x in k] for k in K]).T; Nf=np.array(N.tolist(),float); Yf=np.array(Y.tolist(),float)
    v0f=np.array([float(x) for x in v0]); base=np.linalg.lstsq(Kf,v0f,rcond=None)[0]
    for _ in range(200):
        cc=base*np.exp(rng.normal(0,0.5,len(K))); v=Kf@cc
        if (v<=0).any(): continue
        h=np.exp(rng.uniform(-6,6,n)); J=Nf@np.diag(v)@Yf.T@np.diag(h)
        co=np.poly(J); P=co[1:4]
        if P[2]>=0: continue
        JX=np.delete(np.delete(J,0,0),0,1); cr=np.poly(JX); Rr=cr[1:4]
        if Rr[2]>0: continue
        if P[1]-Rr[1]+P[0]**2>=0: continue
        cand+=1
        if fray(P,Rr) and ffire(P,Rr):
            # exact confirmation
            ccq=[sp.Rational(int(round(x*1e6)),10**6) for x in cc]
            vq=sum((ccq[i]*K[i] for i in range(len(K))),sp.zeros(len(rx),1))
            if not all(x>0 for x in vq): continue
            hq=[sp.Rational(int(round(x*1e6)),10**6) for x in h]
            Jq=N*sp.diag(*vq)*Y.T*sp.diag(*hq)
            Pq=red(sp.expand((lam*sp.eye(n)-Jq).det(method='berkowitz')),c)[1:]
            JXq=Jq.copy(); JXq.row_del(0); JXq.col_del(0)
            Rq=red(sp.expand((lam*sp.eye(n-1)-JXq).det(method='berkowitz')),c-1)[1:]
            Ap,Dp,dr=ray(Pq,Rq); fq=fires(Pq,Rq)
            ok=bool(Jq[0,0]==0 and Pq[2]<0 and Rq[2]<=0 and Ap and Dp and fq)
            found.append({'ok':ok,'rx':str(rx),'v':[str(x) for x in vq],'h':[str(x) for x in hq],'P':[str(x) for x in Pq],'R':[str(x) for x in Rq],'u':str(fq)})
print('candidates(b+A^2<0, saddle, r0<=0):',cand,' found:',len(found))
print(json.dumps(found,indent=0))
