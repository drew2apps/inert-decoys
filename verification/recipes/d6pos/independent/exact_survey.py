# Exact decision on rational states with D6<0<r6: does Psi-Psi0 = Pst/(r6 r) enter the open Q2 for some w>0?
# (<=> a decoy on M fires at some state of the h_M-ray with a6>0 <=> (U) fails at this state)
# A(w) = Pst(iw)*conj(r(iw)); Re A = G(u), Im A = w*K(u), u = w^2.  Firing <=> exists u>0: G(u)<0<K(u).
# Exact: isolate positive real roots of G*K (sympy intervals, exact), test a rational point in each gap.
# Also exact: number of RHP roots of r (Routh via exact Hurwitz minors) and of D, and sanity region D6>0.
import json, sympy as sp, random, sys, time
from fractions import Fraction as Fr
seed=int(sys.argv[1]); N=int(sys.argv[2]); MODE=sys.argv[3]; TL=float(sys.argv[4])
random.seed(seed)
m=json.load(open('mine_DFC_M.json'))
VARS=['hMp','hMpp','hE','hF','hME','hMpE','hMppF','hMpF','a','b']; S=sp.symbols(VARS); SY=dict(zip(VARS,S))
rP=[sp.Poly(sp.sympify(c),*S) for c in m['r']]; DP=[sp.Poly(sp.sympify(c),*S) for c in m['D']]
lam,u=sp.symbols('lam u')
D6e=sp.sympify(m['D'][6]); r6e=sp.sympify(m['r'][6])
c1=sp.diff(D6e,SY['hME']); c0=sp.expand(D6e-SY['hME']*c1)
rs1=sp.diff(r6e,SY['hMppF']); rs0=sp.expand(r6e-SY['hMppF']*rs1)
def ev(P,pt): return sp.Rational(P.eval(tuple(pt[v] for v in VARS))) if True else None
def rnd(sc):
    e=random.uniform(-sc,sc); return sp.Rational(round(2**e*64),64) if 2**e*64>=1 else sp.Rational(1,random.randint(65,4096))
def hurw_nR(c):
    # number of RHP roots via Routh array (exact); returns None if degenerate
    c=[sp.Rational(x) for x in c]
    n=len(c)-1; rows=[c[0::2],c[1::2]]
    rows[1]=rows[1]+[0]*(len(rows[0])-len(rows[1]))
    for k in range(n-1):
        a,b=rows[-2],rows[-1]
        if b[0]==0: return None
        new=[(b[0]*a[i+1]-a[0]*(b[i+1] if i+1<len(b) else 0))/b[0] for i in range(len(a)-1)]+[0]
        rows.append(new)
    first=[r_[0] for r_ in rows[:n+1]]
    if any(f==0 for f in first): return None
    return sum(1 for i in range(len(first)-1) if (first[i]>0)!=(first[i+1]>0))
def decide(pt):
    r=[ev(P,pt) for P in rP]; D=[ev(P,pt) for P in DP]
    r6,D6=r[6],D[6]
    rl=sum(r[i]*lam**(6-i) for i in range(7)); Dl=sum(D[i]*lam**(6-i) for i in range(7))
    if MODE=='U': Pst=sp.expand(r6*Dl-D6*rl)
    elif MODE=='C': Pst=sp.expand(rl+(r6/(-D6))*sp.Rational(11,10)*Dl)   # positive control: p at a saddle h=1.1*h_crit
    else: Pst=sp.expand(Dl)   # region D6>0: Q2 entry of Psi itself
    w=sp.Symbol('w',positive=True)
    A=sp.expand(Pst.subs(lam,sp.I*w)*rl.subs(lam,-sp.I*w))
    G=sp.expand(sp.re(A)); K=sp.expand(sp.im(A)/w)
    G=sp.Poly(G.subs(w,sp.sqrt(u)),u); K=sp.Poly(K.subs(w,sp.sqrt(u)),u)
    Fp=sp.Poly(sp.sqf_part((G*K).as_expr()),u)
    while Fp.eval(0)==0 and not Fp.is_zero: Fp=sp.Poly(sp.cancel(Fp.as_expr()/u),u)
    ivs=[(sp.Rational(lo),sp.Rational(hi)) for (lo,hi),mm in Fp.intervals(inf=0)]
    ivs=sorted(ivs)
    for i in range(len(ivs)-1):
        assert ivs[i][1]<ivs[i+1][0] or ivs[i][1]==ivs[i+1][0] and Fp.eval(ivs[i][1])!=0, 'overlap'
    cands=[]
    left=sp.Integer(0)
    for lo,hi in ivs:
        if lo>left: cands.append((left+lo)/2)
        elif lo==left and left>0 and Fp.eval(left)!=0: cands.append(left)
        left=hi
    cands.append(left*2+1)
    cands=[c for c in cands if c>0]
    fire=any(G.eval(c)<0 and K.eval(c)>0 for c in cands)
    # gap (0, first positive root): signs of G, K at 0+ = signs of their lowest nonzero coefficients
    def s0(Pp):
        cs=Pp.all_coeffs()[::-1]
        return next((c for c in cs if c!=0),0)
    if s0(G)<0 and s0(K)>0: fire=True
    # stability of p at a random h_M with a6 = r6 + h*D6 > 0  (checks 'a6>0 => Hurwitz-stable')
    if D6<0: h=r6/(-D6)*sp.Rational(random.randint(1,999),1000)
    else: h=sp.Rational(random.randint(1,4000),100)*(1 if r6>0 else (-r6/D6))
    pnR=hurw_nR([r[i]+h*D[i] for i in range(7)])
    STATS_p[pnR]=STATS_p.get(pnR,0)+1
    return fire, hurw_nR(r), r6, D6
def sample():
    pt={v:rnd(SC) for v in VARS}
    if MODE in ('U','C'):
        kind=random.random()
        # D6<0 : need c0<0; set hME so D6 = -eps*|c0| .. choose eps
        c0v=c0.subs({SY[v]:pt[v] for v in VARS}); c1v=c1.subs({SY[v]:pt[v] for v in VARS})
        if c0v>=0: return None
        eps=sp.Rational(random.choice([1,2,5,10,50,99]),100) if kind<0.7 else sp.Rational(1,random.choice([10**3,10**5,10**8]))
        pt['hME']=(-c0v*(1-eps))/c1v
        if kind>0.5:
            # push r6 toward 0+ by moving hMppF (r6 affine in hMppF); this also moves D6, recheck
            s0=rs0.subs({SY[v]:pt[v] for v in VARS}); s1=rs1.subs({SY[v]:pt[v] for v in VARS})
            if s1>0 and -s0/s1>0: pt['hMppF']=(-s0/s1)*(1+sp.Rational(1,random.choice([10,100,10**4,10**7])))
        return pt
    return pt
SC=float(sys.argv[5]) if len(sys.argv)>5 else 6
t0=time.time(); stats={'n':0,'fire':0,'rnR':{}, 'skip':0}
fires=[]
STATS_p={}
while stats['n']<N and time.time()-t0<TL:
    pt=sample()
    if pt is None: stats['skip']+=1; continue
    D6v=D6e.subs({SY[v]:pt[v] for v in VARS}); r6v=r6e.subs({SY[v]:pt[v] for v in VARS})
    if MODE in ('U','C') and not (D6v<0<r6v): stats['skip']+=1; continue
    if MODE=='P' and not (D6v>0): stats['skip']+=1; continue
    f,nR,_,_=decide(pt); stats['n']+=1; stats['rnR'][nR]=stats['rnR'].get(nR,0)+1
    if f: stats['fire']+=1; fires.append({k:str(v) for k,v in pt.items()})
print(MODE,'seed',seed,stats,'p nR at a6>0:',STATS_p,'time',round(time.time()-t0))
json.dump(fires,open(f'exact_fires_{MODE}_{seed}.json','w'))
