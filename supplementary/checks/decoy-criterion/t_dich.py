"""Exact decision of the quadrant criterion (Q2) for sampled (state, species) pairs on NINE / NINE_R, plus exact
Q4 double-zero data. python3 -I t_dich.py NET nstates seed span"""
import sys, random, json, time; sys.path.insert(0, '.')
from checklib import *
import flint

def fq(a): return flint.fmpq(a.numerator, a.denominator)
def cp(A):
    n=len(A); return [Fr(int(c.p),int(c.q)) for c in flint.fmpq_mat(n,n,[fq(e) for r in A for e in r]).charpoly().coeffs()]
def a2f(a):  # arb -> (lo, hi) Fractions, exact
    m,e=a.mid().man_exp(); r,f=a.rad().man_exp()
    mid=Fr(int(m))*(Fr(2)**int(e)); rad=Fr(int(r))*(Fr(2)**int(f))
    return mid-rad, mid+rad
def to_fmpz(p):
    from math import lcm
    L=1
    for c in p: L=lcm(L,Fr(c).denominator)
    return flint.fmpz_poly([int(Fr(c)*L) for c in p])
def quadrant(pr, rr):
    """exists w>0: Re(p(iw) conj r(iw))<0 and Im(...)>0 ?  exact; returns witness w (Fraction) or None"""
    pR,pI=at_iw_polys(pr); rR,rI=at_iw_polys(rr)
    ReN=padd(pmul(pR,rR),pmul(pI,rI)); ImN=padd(pmul(pI,rR),[-c for c in pmul(pR,rI)])
    g=to_fmpz(ReN)*to_fmpz(ImN)
    while g.degree()>0 and g[0]==0: g=flint.fmpz_poly(list(g.coeffs())[1:])
    g=g//g.gcd(g.derivative())        # squarefree
    roots=sorted([a2f(z.real) for z,_ in g.complex_roots() if z.imag==0], key=lambda t:t[0])
    for i in range(1,len(roots)):
        assert roots[i-1][1]<roots[i][0], 'balls overlap'
    pos=[t for t in roots if t[1]>0]
    if pos and pos[0][0]<=0: raise RuntimeError('ball straddles 0')
    pts=[]; prev=Fr(0)
    for lo,hi in pos:
        pts.append((prev+lo)/2); prev=hi
    pts.append(prev+1 if prev>0 else Fr(1)); pts.append(2*prev+10)
    for w in pts:
        if peval(ReN,w)<0 and peval(ImN,w)>0: return w
    return None

def main():
    net=sys.argv[1]; ns=int(sys.argv[2]); seed=int(sys.argv[3]); span=int(sys.argv[4]) if len(sys.argv)>4 else 6
    rx=NINE_RX if net=='NINE' else NINE_R_RX
    N,Y=parse(NINE_SP,rx); E=efms(N); rng=random.Random(seed)
    tab={}; dz=dict(n=0,W_pos=0,mult2=0,others_stable=0); unstable_pos=0; t0=time.time(); misses=[]; extra=[]; dzbad=[]
    for t in range(ns):
        x=[Fr(2)**rng.randint(-span,span) for _ in NINE_SP]
        cs=[Fr(2)**rng.randint(-span,span) for _ in E]
        if span<0: pass
        v=[sum(c*e[1][e[0].index(j)] for c,e in zip(cs,E) if j in e[0]) for j in range(len(rx))]
        J=jac(N,Y,v,x); p=strip(cp(J),3); a6=p[0]
        stable=hurwitz_ok(p)
        if not stable and a6>0: unstable_pos+=1
        for i,X in enumerate(NINE_SP):
            r=strip(cp(minor(J,i)),2); r0=r[0]
            key=('saddle' if a6<0 else ('stable' if stable else 'unstable_a6pos'), 'r0+' if r0>0 else ('r0-' if r0<0 else 'r00'), X)
            w=quadrant(p,r)
            d=tab.setdefault(str(key),[0,0]); d[0]+=1; d[1]+=(w is not None)
            if w is not None and not (a6<0 and r0>0):
                extra.append(dict(t=t,X=X,x=[str(e) for e in x],c=[str(e) for e in cs],w=str(w),a6=str(a6),r0=str(r0)))
            if a6<0 and r0>0:
                W=p[1]*r0-p[0]*r[1]; dz['n']+=1; dz['W_pos']+=(W>0)
                al=p[0]**2/W; be=-p[0]*r0/W
                G=padd(padd([0]+p,[be*c for c in p]),[al*c for c in r])
                assert G[0]==0 and G[1]==0
                dz['mult2']+=(G[2]!=0)
                hs=hurwitz_ok(G[2:]); dz['others_stable']+=hs
                if not hs: dzbad.append(dict(t=t,X=X,x=[str(e) for e in x],c=[str(e) for e in cs]))
                if w is None: misses.append((t,X))
    A=[0,0]; B=[0,0]
    for k,(n_,h_) in tab.items():
        g=A if ("'saddle', 'r0+'" in k) else B
        g[0]+=n_; g[1]+=h_
    res=dict(net=net,ns=ns,seed=seed,span=span,secs=round(time.time()-t0),unstable_with_a6_pos=unstable_pos,
             saddle_r0pos=A,others=B,double_zero=dz,misses=misses,table=tab,converse_counterexamples=extra,dz_unstable=dzbad)
    json.dump(res,open('dich_%s_%d_%d.json'%(net,seed,span),'w'),indent=0)
    print({k:res[k] for k in ('net','ns','seed','span','secs','unstable_with_a6_pos','saddle_r0pos','others','double_zero','misses')})
main()
