# Independent check of the Hurwitz determinant used by chart_check.py.
# chart_check.py builds Delta5 of Q_t = r + t*lam*D symbolically (cofactor expansion + the q5*H4 - q6*minor
# identity). Here the same polynomial is rebuilt the same way and compared, at random rational points, with
# (i) the determinant of the numeric 5x5 Hurwitz matrix by exact Fraction Gaussian elimination and
# (ii) +/- Res_x(h, g) where Q = h(lam^2) + lam*g(lam^2) (sympy). Exact arithmetic only.
# Usage: python3 -I delta5_check.py [NTRIALS]   (NET=DFC by default)
import sympy as sp, json, sys, flint, random, os
from fractions import Fraction as Fr
NET=os.environ.get('NET','DFC'); NT=int(sys.argv[1]) if len(sys.argv)>1 else 12
d=json.load(open(f'{NET}_M.json'))
V=d['vars']+['t']; ctx=flint.fmpz_mpoly_ctx.get(V,'lex'); zero=ctx.from_dict({}); S=sp.symbols(V)
def conv(e):
    e=sp.expand(e)
    return zero if e==0 else ctx.from_dict({tuple(int(x) for x in m):int(c) for m,c in sp.Poly(e,*S).as_dict().items()})
rs=[sp.sympify(s) for s in d['r']]; Ds=[sp.sympify(s) for s in d['D']]
r=[conv(x) for x in rs]; D=[conv(x) for x in Ds]
t=ctx.gens()[-1]; Dk={5-i:D[i+1] for i in range(6)}
q=[r[i]+t*Dk.get(5-i,zero) for i in range(7)]
def H(k): return [[(q[2*j-i] if 0<=2*j-i<=6 else zero) for j in range(1,k+1)] for i in range(1,k+1)]
def det(M):
    if len(M)==1: return M[0][0]
    s=zero
    for j in range(len(M)):
        if M[0][j]!=0: s+=(-1)**j*M[0][j]*det([row[:j]+row[j+1:] for row in M[1:]])
    return s
M5=H(5); mn=[[M5[i][j] for j in range(5) if j!=4] for i in range(5) if i!=3]
D5=q[5]*det(H(4))-q[6]*det(mn)
tS=sp.Symbol('t'); lam=sp.Symbol('lam')
Qs=sp.expand(sum(rs[i]*lam**(6-i) for i in range(7))+tS*lam*sum(Ds[i]*lam**(6-i) for i in range(7)))
qs=sp.Poly(Qs,lam).all_coeffs(); assert len(qs)==7
random.seed(20261219)
for trial in range(NT):
    pt={v:Fr(random.randint(1,40),random.randint(1,40)) for v in V}
    sub={sp.Symbol(v):sp.Rational(pt[v].numerator,pt[v].denominator) for v in V}
    c=[sp.Rational(x.subs(sub)) for x in qs]; cf=[Fr(int(x.p),int(x.q)) for x in c]
    M=[[(cf[2*(j+1)-(i+1)] if 0<=2*(j+1)-(i+1)<=6 else Fr(0)) for j in range(5)] for i in range(5)]
    dv=Fr(1)
    for col in range(5):
        piv=next((i for i in range(col,5) if M[i][col]!=0),None)
        if piv is None: dv=Fr(0); break
        if piv!=col: M[col],M[piv]=M[piv],M[col]; dv=-dv
        dv*=M[col][col]
        for i in range(col+1,5):
            f=M[i][col]/M[col][col]
            for j in range(col,5): M[i][j]-=f*M[col][j]
    num=Fr(0)
    for mon,co in zip(D5.monoms(),D5.coeffs()):
        term=Fr(int(co))
        for v,e in zip(V,mon):
            if e: term*=pt[v]**int(e)
        num+=term
    assert num==dv,('gauss',trial)
    x=sp.Symbol('x')
    R=sp.resultant(c[0]*x**3+c[2]*x**2+c[4]*x+c[6], c[1]*x**2+c[3]*x+c[5], x)
    assert R==sp.Rational(dv.numerator,dv.denominator) or R==-sp.Rational(dv.numerator,dv.denominator),('res',trial)
print(NET,'Delta5 terms',len(D5),'agrees with Gaussian elimination and resultant at',NT,'random rational points')
