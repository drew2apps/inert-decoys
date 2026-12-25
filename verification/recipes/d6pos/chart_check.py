# Positivity of a Hurwitz determinant of Q_t = r + t*lam*D (X = M, DFC) on one piece of {D6 > 0}.
# Usage: chart_check.py PIECE k
import sympy as sp, json, sys, time, flint, random, resource
from fractions import Fraction as Fr
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from charts import charts
piece,kk=sys.argv[1],int(sys.argv[2])
NET=os.environ.get('NET','DFC')
d=json.load(open(f'{NET}_M.json'))
V=d['vars']+['t']; ctx=flint.fmpz_mpoly_ctx.get(V,'lex'); zero=ctx.from_dict({}); S=sp.symbols(V)
def conv(e,cx,SS):
    e=sp.expand(e)
    return cx.from_dict({}) if e==0 else cx.from_dict({tuple(int(x) for x in m):int(c) for m,c in sp.Poly(e,*SS).as_dict().items()})
r=[conv(sp.sympify(s),ctx,S) for s in d['r']]; D=[conv(sp.sympify(s),ctx,S) for s in d['D']]
t=ctx.gens()[-1]; Dk={5-i:D[i+1] for i in range(6)}
q=[r[i]+t*Dk.get(5-i,zero) for i in range(7)]
def H(k): return [[(q[2*j-i] if 0<=2*j-i<=6 else zero) for j in range(1,k+1)] for i in range(1,k+1)]
def det(M):
    if len(M)==1: return M[0][0]
    s=zero
    for j in range(len(M)):
        if M[0][j]!=0: s+=(-1)**j*M[0][j]*det([row[:j]+row[j+1:] for row in M[1:]])
    return s
if kk==5:
    M5=H(5); mn=[[M5[i][j] for j in range(5) if j!=4] for i in range(5) if i!=3]
    Dl=q[5]*det(H(4))-q[6]*det(mn)
else: Dl=det(H(kk))
CH,vv,z=charts(); sub,newv=CH[piece]
_D6=sp.factor(sp.sympify(d['D'][6])); _pre=sp.Mul(*[f**m for f,m in sp.factor_list(_D6)[1] if not any(str(s_).startswith('h') for s_ in f.free_symbols)])
D6s=sp.expand(sp.cancel(sp.sympify(d['D'][6])/_pre))   # D6 divided by its positive prefactor (a, b, a+u_i, b+u_j)
hME=vv['hME']; c1=sp.expand(sp.diff(D6s,hME)); c0=sp.expand(D6s-hME*c1)
sub=dict(sub)
if piece in ('P1a','P1b'):
    c0s=sp.together(c0.subs(sub)); c1s=sp.together(c1.subs(sub))
    sub[hME]=sp.together((z-c0s)/c1s); newv=newv+[z]
subvars=list(sub.keys())
W=[n for n in V if sp.Symbol(n) not in subvars]+[str(x) for x in newv]
cw=flint.fmpz_mpoly_ctx.get(W,'lex'); Sw=sp.symbols(W)
# numerator/denominator of each substituted variable as polynomials in W
ND={}
for x,e in sub.items():
    n_,d_=sp.fraction(sp.together(e)); ND[x]=(conv(n_,cw,Sw),conv(d_,cw,Sw),sp.expand(n_),sp.expand(d_))
degs=dict(zip(V,[int(e) for e in Dl.degrees()]))
keep=[n for n in V if sp.Symbol(n) not in subvars]
Vh=keep+sum([[str(x),'Y_'+str(x)] for x in subvars],[])
ch=flint.fmpz_mpoly_ctx.get(Vh,'lex')
imgs=[cw.gens()[W.index(n)] for n in keep]+sum([[ND[x][0],ND[x][1]] for x in subvars],[])
SPLIT=[n for n in (sys.argv[3].split(',') if len(sys.argv)>3 else [])]
assert all(n in keep for n in SPLIT)
it=V.index('t'); ik=[V.index(n) for n in keep]; isub=[V.index(str(x)) for x in subvars]
from collections import defaultdict
sl=defaultdict(dict)
for m,c in zip(Dl.monoms(),Dl.coeffs()):
    m=[int(e) for e in m]
    key=(m[it],)+tuple(m[V.index(n)] for n in SPLIT)
    sl[key][tuple(m[j] for j in ik)+sum(((m[j],degs[V[j]]-m[j]) for j in isub),())]=int(c)
del Dl
if os.environ.get('PLANT_FLIP'):     # planted control: the t^0 slice of Delta5 negated (its image must be all negative)
    _k0 = min(sl); sl[_k0] = {m: -c for m, c in sl[_k0].items()}
print(NET,piece,'Delta',kk,'substituted',[str(x) for x in subvars],'new',[str(x) for x in newv],flush=True)
tot=0;totneg=0
for td in sorted(sl):
    t1=time.time(); R_=ch.from_dict(sl[td]).compose(*imgs,ctx=cw)
    n=len(R_); neg=0
    for c in R_.coeffs():
        if c<0: neg+=1
    # exact spot check at a random positive integer point of the new coordinates
    pt={x:random.randint(1,9) for x in W}
    old={sp.Symbol(n):sp.Integer(pt[n]) for n in keep}
    for x in subvars: old[x]=sp.Rational(int(ND[x][2].subs({sp.Symbol(k):v for k,v in pt.items()})),int(ND[x][3].subs({sp.Symbol(k):v for k,v in pt.items()})))
    lhs=sp.Integer(0)
    for mm,cc in sl[td].items():
        term=sp.Integer(cc)
        for j,nm in enumerate(keep):
            if mm[j]: term*=sp.Integer(pt[nm])**mm[j]
        for jj,x in enumerate(subvars):
            term*=old[x]**mm[len(keep)+2*jj]
        lhs+=term
    for jj,x in enumerate(subvars):
        lhs*=sp.Integer(int(ND[x][3].subs({sp.Symbol(k):v for k,v in pt.items()})))**degs[str(x)]
    assert lhs==int(R_(*[pt[x] for x in W])), ('mismatch',td)
    bnd=[b for b in os.environ.get('BND','').split(',') if b]
    for b in bnd:
        R0=R_.subs({b:0}); n0=len(R0); neg0=sum(1 for c in R0.coeffs() if c<0)
        print(f'    boundary {b}=0: terms {n0} negative {neg0}',flush=True); del R0
    tot+=n; totneg+=neg
    print(f'  t^{td}: terms {n} negative {neg} ({time.time()-t1:.1f}s, maxrss {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024} MB) spot OK',flush=True)
    del R_
print(piece,'Delta',kk,'TOTAL terms',tot,'negative',totneg)
