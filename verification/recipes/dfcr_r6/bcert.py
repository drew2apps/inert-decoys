"""Chart-then-expand certificate in binding-flux variables.
P(c0,c1,b1..b4; h) with b1=c0+c2, b2=c1+c3, b3=c1+c4, b4=c0+c5. The chart acts only on h, the b-expansion only on c, so
they commute: chart image first (small, in b-variables), then for each chart monomial mu its coefficient
Q_mu(c0,c1,b) is expanded in c0..c5 and checked (only when Q_mu has a negative coefficient). Slices: d0 = deg(c0)+deg(b1)+deg(b4)
is preserved by the expansion, so slicing by d0 is exact."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import time, flint, collections
from baseB import *
from dominate import certify as dom_certify
NCB=6
sm=flint.fmpz_mpoly_ctx.get(('c0','c1','c2','c3','c4','c5'),'lex'); C=sm.gens()
SUB=[C[0],C[1],C[0]+C[2],C[1]+C[3],C[1]+C[4],C[0]+C[5]]
def d0(e): return e[0]+e[2]+e[5]
def dslices(p):
    by={}
    for e,c in p.to_dict().items(): by.setdefault(d0(e),{})[e]=c
    return {k:cx.from_dict(v) for k,v in by.items()}
_pw={}
def pw(i,n):
    if (i,n) not in _pw: _pw[(i,n)]=SUB[i]**n
    return _pw[(i,n)]
def expand(Q):
    out=sm.from_dict({})
    for e,c in Q.items():
        t=sm.from_dict({(0,)*6:int(c)})
        for i,x in enumerate(e):
            if x: t*=pw(i,int(x))
        out+=t
    return out
def check_image(img):
    groups=collections.defaultdict(dict)
    for e,c in img.to_dict().items(): groups[tuple(e[NCB:])][tuple(e[:NCB])]=c
    nneg_groups=0; exp_terms=0; final_neg=0; dom=0
    for mu,Q in groups.items():
        if all(c>0 for c in Q.values()): continue
        nneg_groups+=1
        if dom_certify({k:int(v) for k,v in Q.items()}): dom+=1; continue
        X=expand(Q); exp_terms+=len(X)
        final_neg+=sum(1 for c in X.to_dict().values() if c<0)
    return dict(image=len(img),groups=len(groups),groups_with_neg=nneg_groups,dominated=dom,expanded_terms=exp_terms,final_neg=final_neg)
CHUNK=int(os.environ.get('CHUNK','300'))
def substd(p,var,num,den,d):
    """p(var -> num/den) * den^d with a FORCED common d >= deg_var(p) (so chunk images are commensurate)."""
    j=NEW.index(var); dct=p.to_dict()
    assert max((e[j] for e in dct),default=0)<=d
    pn=[ONE]; pd=[ONE]
    for k in range(d): pn.append(pn[-1]*num); pd.append(pd[-1]*den)
    by={}
    for e,c in dct.items():
        e2=list(e); k=e2[j]; e2[j]=0; by.setdefault(k,{})[tuple(e2)]=c
    out=ZERO
    for k,dd in by.items(): out+=cx.from_dict(dd)*pn[k]*pd[d-k]
    return out
def steps(case):
    if case=='R6':   # r6 chart (M7): hMppF = (A0 + w)/C1, w := v ; positive whenever r6 > 0
        return [('hMppF',f*q*z*(e+m)+v,e*f*m+2*e*m*z+e*q*z+m*q*z)]
    if case=='A':
        return [('hMpE',m*y*s,z),('s',g0+sig,g1),('hE',nu+v,kap),('hMppF',f+u,ONE)]
    return [('hMpE',m*y*s,z),('s',g0*(e+m)*u+g1*(e*f+2*e*z)*t_, g1*(e+m)*u*(1+t_)),('hE',m*(u+y+z)+v,z),('hF',y+u,ONE)]
def deg(p,var):
    j=NEW.index(var); return max((e[j] for e in p.to_dict()),default=0)
def degrees_and_chunks(p,case):
    st=steps(case); items=list(p.to_dict().items())
    chunks=[cx.from_dict(dict(items[i:i+CHUNK])) for i in range(0,len(items),CHUNK)]
    ds=[]
    for i,(var,num,den) in enumerate(st):
        mx=0
        for c_ in chunks:
            q_=c_
            for (v_,n_,d_),dd in zip(st[:i],ds): q_=substd(q_,v_,n_,d_,dd)
            mx=max(mx,deg(q_,var))
        ds.append(mx)
    return st,ds,chunks
def check_bucketed(p,case,K):
    """same result as check_image(chart_chunked(p,case)) but holds only 1/K of the chart monomials at a time"""
    st,ds,chunks=degrees_and_chunks(p,case)
    tot=dict(image=0,groups=0,groups_with_neg=0,dominated=0,expanded_terms=0,final_neg=0)
    for j in range(K):
        groups=collections.defaultdict(dict)
        for c_ in chunks:
            q_=c_
            for (v_,n_,d_),dd in zip(st,ds): q_=substd(q_,v_,n_,d_,dd)
            for e,c in q_.to_dict().items():
                mu=tuple(e[NCB:])
                if hash(mu)%K!=j: continue
                g=groups[mu]; ce=tuple(e[:NCB]); g[ce]=g.get(ce,0)+int(c)
            del q_
        for mu in list(groups):
            Q={a:b for a,b in groups.pop(mu).items() if b!=0}
            if not Q: continue
            tot['groups']+=1; tot['image']+=len(Q)
            if all(c>0 for c in Q.values()): continue
            tot['groups_with_neg']+=1
            if dom_certify(Q): tot['dominated']+=1; continue
            X=expand(Q); tot['expanded_terms']+=len(X); tot['final_neg']+=sum(1 for c in X.to_dict().values() if c<0)
    return tot
def chart_chunked(p,case):
    st=steps(case); items=list(p.to_dict().items())
    chunks=[cx.from_dict(dict(items[i:i+CHUNK])) for i in range(0,len(items),CHUNK)]
    ds=[]
    for i,(var,num,den) in enumerate(st):      # exact common degree of step i, given forced degrees of steps < i
        mx=0
        for c_ in chunks:
            q_=c_
            for (v_,n_,d_),dd in zip(st[:i],ds): q_=substd(q_,v_,n_,d_,dd)
            mx=max(mx,deg(q_,var))
        ds.append(mx)
    img=ZERO
    for c_ in chunks:
        q_=c_
        for (v_,n_,d_),dd in zip(st,ds): q_=substd(q_,v_,n_,d_,dd)
        img+=q_
    return img
def certify(P,label,cases='AB',log=print):
    for d,sl in sorted(dslices(P).items()):
        for case in cases:
            t=time.time(); img=chart_chunked(sl,case)
            rec=dict(label=label,case=case,d0=d,n_in=len(sl),**check_image(img),sec=round(time.time()-t,1)); del img
            log(rec)
            yield rec
