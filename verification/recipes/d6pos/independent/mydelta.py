# Own Delta5 of Q_t = r + t*lam*D (X=M, DFC), flint, cofactor expansion along the FIRST COLUMN.
# Verified at random rational points against (i) Fraction Gaussian elimination of the numeric Hurwitz matrix,
# (ii) +-Res_x(h,g) with Q = h(lam^2)+lam*g(lam^2) (sympy).  Saves the polynomial as flint string-free dict? no: keep in memory.
import flint, json, sympy as sp, random, sys
from fractions import Fraction as F
V=['hMp','hMpp','hE','hF','hME','hMpE','hMppF','hMpF','a','b','t']
ctx=flint.fmpz_mpoly_ctx.get(V,'deglex'); S=sp.symbols(V)
def conv(e):
    e=sp.expand(e)
    if e==0: return ctx.from_dict({})
    return ctx.from_dict({tuple(int(k) for k in m):int(c) for m,c in sp.Poly(e,*S).as_dict().items()})
m=json.load(open('mine_DFC_M.json'))
r=[sp.sympify(c) for c in m['r']]; D=[sp.sympify(c) for c in m['D']]
tS=sp.Symbol('t'); lam=sp.Symbol('lam')
Qs=sp.expand(sum(r[i]*lam**(6-i) for i in range(7))+tS*lam*sum(D[i]*lam**(6-i) for i in range(7)))
qs=sp.Poly(Qs,lam).all_coeffs(); assert len(qs)==7
q=[conv(c) for c in qs]
zero=ctx.from_dict({})
def Hm(k): return [[(q[2*(j+1)-(i+1)] if 0<=2*(j+1)-(i+1)<=6 else zero) for j in range(k)] for i in range(k)]
def det(M):
    n=len(M)
    if n==1: return M[0][0]
    s=zero
    for i in range(n):
        if M[i][0]!=0:
            minor=[row[1:] for kk,row in enumerate(M) if kk!=i]
            s+=(-1)**i*M[i][0]*det(minor)
    return s
def Delta(k): return det(Hm(k))
def numcheck(P,k,ntr=12):
    for _ in range(ntr):
        pt={v:F(random.randint(1,40),random.randint(1,40)) for v in V}
        c=[F(sp.Rational(x.subs({sp.Symbol(v):sp.Rational(pt[v].numerator,pt[v].denominator) for v in V})).p, sp.Rational(x.subs({sp.Symbol(v):sp.Rational(pt[v].numerator,pt[v].denominator) for v in V})).q) for x in qs]
        M=[[ (c[2*(j+1)-(i+1)] if 0<=2*(j+1)-(i+1)<=6 else F(0)) for j in range(k)] for i in range(k)]
        # Fraction Gaussian elimination
        M=[row[:] for row in M]; dv=F(1)
        for col in range(k):
            piv=next((i for i in range(col,k) if M[i][col]!=0),None)
            if piv is None: dv=F(0); break
            if piv!=col: M[col],M[piv]=M[piv],M[col]; dv=-dv
            dv*=M[col][col]
            for i in range(col+1,k):
                f=M[i][col]/M[col][col]
                for j in range(col,k): M[i][j]-=f*M[col][j]
        # evaluate flint poly at fraction point: multiply out denominators
        num=F(0)
        for mon,cf in zip(P.monoms(),P.coeffs()):
            term=F(int(cf))
            for v,e in zip(V,mon):
                if e: term*=pt[v]**int(e)
            num+=term
        assert num==dv,(k,num,dv)
        if k==5:
            x=sp.Symbol('x'); cc=[sp.Rational(z.numerator,z.denominator) for z in c]
            hpoly=cc[0]*x**3+cc[2]*x**2+cc[4]*x+cc[6]; gpoly=cc[1]*x**2+cc[3]*x+cc[5]
            R=sp.resultant(hpoly,gpoly,x)
            assert R==sp.Rational(dv.numerator,dv.denominator) or R==-sp.Rational(dv.numerator,dv.denominator),('res',R,dv)
    return True
if __name__=='__main__':
    for k in (1,2,3,4,5):
        P=Delta(k); print('Delta',k,'terms',len(P),'negative',sum(1 for c in P.coeffs() if c<0),'numcheck',numcheck(P,k,6 if k<5 else 12),flush=True)
