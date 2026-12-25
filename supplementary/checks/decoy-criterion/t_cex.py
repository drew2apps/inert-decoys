"""Turn converse counterexamples (stable core state, imaginary pair from one inert binder) into clean exact witnesses,
verified on the extended network built from reactions. python3 -I t_cex.py dich_*.json"""
import sys, json; sys.path.insert(0,'.')
from checklib import *
import numpy as np, flint
def fq(a): return flint.fmpq(a.numerator, a.denominator)
def cp(A):
    n=len(A); return [Fr(int(c.p),int(c.q)) for c in flint.fmpq_mat(n,n,[fq(e) for r in A for e in r]).charpoly().coeffs()]
def at(p,w):
    R,I=at_iw_polys(p); return peval(R,w),peval(I,w)
def polydiv(num,den):
    num=list(num); q=[Fr(0)]*(len(num)-len(den)+1)
    for k in range(len(q)-1,-1,-1):
        q[k]=num[k+len(den)-1]/den[-1]
        for j,d in enumerate(den): num[k+j]-=q[k]*d
    return q,num[:len(den)-1]
out=[]
for f in sys.argv[1:]:
    D=json.load(open(f)); net=D['net']; rx=NINE_RX if net=='NINE' else NINE_R_RX
    N,Y=parse(NINE_SP,rx); E=efms(N)
    for e in D['converse_counterexamples']:
        x=[Fr(s) for s in e['x']]; cs=[Fr(s) for s in e['c']]; i=NINE_SP.index(e['X'])
        v=[sum(c*m[1][m[0].index(j)] for c,m in zip(cs,E) if j in m[0]) for j in range(len(rx))]
        J=jac(N,Y,v,x); p=strip(berkowitz(J),3); r=strip(berkowitz(minor(J,i)),2)
        assert hurwitz_ok(p), 'core not stable'
        w0=Fr(e['w']); wq=None
        for den in [2**k for k in range(0,60)]:
            for cand in (Fr(w0).limit_denominator(den),):
                if cand<=0: continue
                pr,pi=at(p,cand); rr,ri=at(r,cand)
                ReN=pr*rr+pi*ri; ImN=pi*rr-pr*ri
                if ReN<0 and ImN>0: wq=cand; break
            if wq: break
        pr,pi=at(p,wq); rr,ri=at(r,wq)
        # Phi = p/(r) (reduced); Q2 formulas
        den=rr*rr+ri*ri; ReP=(pr*rr+pi*ri)/den; ImP=(pi*rr-pr*ri)/den
        beta=wq*(-ReP)/ImP; alpha=ImP*(beta*beta+wq*wq)/wq
        kon=beta/(2*x[i]); koff=beta/2; z=alpha/kon; xz=kon*x[i]*z/koff
        X=e['X']; sp2=NINE_SP+['Z',X+'Z']; rx2=rx+[X+'+Z>'+X+'Z',X+'Z>'+X+'+Z']
        N2,Y2=parse(sp2,rx2); v2=v+[kon*x[i]*z,koff*xz]; x2=x+[z,xz]
        ss=all(sum(N2[a][b]*v2[b] for b in range(len(rx2)))==0 for a in range(11))
        k2=[v2[r_]/np.prod([x2[s]**Y2[s][r_] for s in range(11)]) for r_ in range(len(rx2))]
        J2=jac(N2,Y2,v2,x2); chi=berkowitz(J2); assert chi==cp(J2)
        m=next(a for a,c in enumerate(chi) if c!=0)
        q,rem=polydiv(chi[m:],[wq*wq,0,1]); div=all(t==0 for t in rem)
        others=hurwitz_ok(q)
        # transversality: d lambda/d alpha at iw for G=(l+b)p+a r : -r/G'
        G=padd(padd([0]+p,[beta*c for c in p]),[alpha*c for c in r]); dG=[k*c for k,c in enumerate(G)][1:]
        nr,ni=at(r,wq); dr,di=at(dG,wq); trans=-(nr*dr+ni*di)/(dr*dr+di*di)
        ev=np.linalg.eigvals(np.array([[float(t) for t in row] for row in J2]))
        rec=dict(net=net,X=X,x=[str(t) for t in x2],k=[str(t) for t in k2],reactions=rx2,omega=str(wq),alpha=str(alpha),beta=str(beta),
                 kon=str(kon),koff=str(koff),a6=str(p[0]),r0=str(r[0]),core_stable_exact=True,steady_state=ss,zero_mult=m,
                 divisible=div,other_roots_stable_exact=others,transversality_sign=(1 if trans>0 else -1 if trans<0 else 0),
                 max_float_re_excluding_pair=float(sorted(ev.real)[-3]),Z_bound_frac=float(xz/(xz+x[i])))
        out.append(rec)
        print(net,X,'w=',wq,'ss',ss,'zero mult',m,'div',div,'others stable',others,'trans sign',rec['transversality_sign'],
              'Re sorted top3 (float)',[round(t,8) for t in sorted(ev.real)[-3:]])
json.dump(out,open('converse_counterexamples.json','w'),indent=1)
