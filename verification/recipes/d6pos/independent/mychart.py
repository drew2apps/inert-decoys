import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
# Own chart positivity check: Delta5(Q_t) (own first-column expansion, mydelta.py), sliced by monomials in
# SPLIT vars (unsubstituted, nonnegative), substituted variable-by-variable by homogeneous Horner
#   sum_k P_k x^k  ->  sum_k P_k N^k Dn^(d-k),  d = degree of the slice in x,
# with per-slice degrees (each slice is >= 0 separately, which suffices).  Exact random-point check per slice.
# Usage: mychart.py PIECE SPLITVARS [only_t]
import flint, sympy as sp, sys, random, time, resource, gc
from fractions import Fraction as F
import mydelta as MD
piece=sys.argv[1]; SPLIT=sys.argv[2].split(',')
ONLY=None if len(sys.argv)<4 else set(int(x) for x in sys.argv[3].split(','))
V=MD.V
hMp,hMpp,hE,hF,hME,hMpE,hMppF,hMpF,a,b=sp.symbols('hMp hMpp hE hF hME hMpE hMppF hMpF a b')
tau,w,sig,z,rho=sp.symbols('tau w sig z rho')
K2=hE*hF*hMp+hE*hF*hMpp+hE*hMp*hMpp+hF*hMp*hMpp
c1=sp.expand(hE*hF*hMp*hMppF/hMppF) # placeholder overwritten below
D6s=sp.expand(sp.sympify(MD.m['D'][6])/(a**3*b**3)); c1=sp.expand(sp.diff(D6s,hME)); c0=sp.expand(D6s-hME*c1)
if piece=='P2':
    sub={hMpp:hE+tau, hMppF:(K2.subs(hMpp,hE+tau)+w)/(hMp*tau)}; new=['tau','w']; BND=['w']
elif piece=='P1a':
    sub={hE:hMpp+sig}; sub[hME]=(z-c0.subs(sub))/c1.subs(sub); new=['sig','z']; BND=['sig','z']
elif piece=='P1b':
    sub={hMpp:hE+tau, hMppF:K2.subs(hMpp,hE+tau)/(hMp*tau*(1+rho))}
    sub[hME]=(z-c0.subs(sub))/c1.subs(sub); new=['tau','rho','z']; BND=['z']
subn=[str(x) for x in sub]
W=[v for v in V if v not in subn]+new
cw=flint.fmpz_mpoly_ctx.get(W,'deglex'); SW=sp.symbols(W)
def convW(e):
    e=sp.expand(e)
    return cw.from_dict({tuple(int(k) for k in mm):int(c) for mm,c in sp.Poly(e,*SW).as_dict().items()})
ND={}
for x,e in sub.items():
    n_,d_=sp.fraction(sp.cancel(sp.together(e)))
    assert all(t.as_coeff_Mul()[0]>0 for t in sp.Add.make_args(sp.expand(n_))), 'num sign'
    assert all(t.as_coeff_Mul()[0]>0 for t in sp.Add.make_args(sp.expand(d_))), 'den sign'
    ND[str(x)]=(convW(n_),convW(d_),sp.expand(n_),sp.expand(d_))
t0=time.time(); P=MD.Delta(5); print(piece,'Delta5 terms',len(P),round(time.time()-t0,1),'s',flush=True)
iS=[V.index(s) for s in SPLIT]
slices={}
for mon,cf in zip(P.monoms(),P.coeffs()):
    key=tuple(int(mon[i]) for i in iS)
    if ONLY is not None and key[0] not in ONLY: continue
    slices.setdefault(key,[]).append((mon,cf))
del P; gc.collect()
Wpos={v:W.index(v) for v in W}
tot=0; totneg=0; bad=[]
for key in sorted(slices):
    t1=time.time(); terms=slices[key]
    # group by exponents of substituted vars; map the rest into W
    isub=[V.index(s) for s in subn]
    grp={}
    for mon,cf in terms:
        e=tuple(int(mon[i]) for i in isub)
        mw=[0]*len(W)
        for i,v in enumerate(V):
            if v not in subn: mw[Wpos[v]]=int(mon[i])
        grp.setdefault(e,{})[tuple(mw)]=int(cf)
    G={e:cw.from_dict(dct) for e,dct in grp.items()}; del grp
    # sequential Horner substitution
    for js,sname in enumerate(subn):
        N_,Dn,_,_=ND[sname]
        d=max(e[js] for e in G)
        by={}
        for e,pol in G.items():
            rest=e[:js]+(0,)+e[js+1:]
            by.setdefault(rest,{})[e[js]]=pol
        G2={}
        for rest,dk in by.items():
            dd=max(dk); Hh=dk.get(dd)
            Dpow=Dn**0
            for k in range(dd-1,-1,-1):
                Dpow=Dpow*Dn
                Hh=Hh*N_+(dk[k]*Dpow if k in dk else 0)
            # pad to slice-uniform degree d in this variable
            Hh=Hh*Dn**(d-dd)
            G2[rest]=G2.get(rest,0)+Hh
        G=G2
    assert len(G)==1; R=list(G.values())[0]
    n=len(R); neg=sum(1 for c in R.coeffs() if c<0)
    # exact random check: R(pt) == slice(old(pt)) * prod Dn(pt)^d
    pt={v:random.randint(1,9) for v in W}; spt={sp.Symbol(v):pt[v] for v in W}
    old={}; mult=1
    for js,sname in enumerate(subn):
        num=int(ND[sname][2].subs(spt)); den=int(ND[sname][3].subs(spt)); old[sname]=F(num,den)
        dmax=max(int(mon[V.index(sname)]) for mon,_ in terms); mult*=F(den)**dmax
    val=F(0)
    for mon,cf in terms:
        tt=F(int(cf))
        for i,v in enumerate(V):
            ex=int(mon[i])
            if ex: tt*= (old[v] if v in old else F(pt[v]))**ex
        val+=tt
    ok=(val*mult==int(R(*[pt[v] for v in W])))
    bl=[]
    for bv in BND:
        R0=R.subs({bv:0}); bl.append((bv,len(R0),sum(1 for c in R0.coeffs() if c<0))); del R0
    print(f'  slice {key}: terms {n} negative {neg} check {ok} bnd {bl} ({time.time()-t1:.1f}s, rss {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024} MB)',flush=True)
    if not ok or neg: bad.append(key)
    tot+=n; totneg+=neg; del R,G; slices[key]=None; gc.collect()
print(piece,'TOTAL',tot,'negative',totneg,'bad',bad)
