"""Example second (decoy on MpF, core totals (25, 8, 15)): (G3)-(G5) of Theorem genrelax by exact algebra and
300-bit ball arithmetic (Arb via python-flint).  Steps: (a) the critical set S is a graph over xi = [MpF] in (0, 2):
the cubic for q = [Mp] has exactly one sign change of coefficients for every xi in (0, 2) (exact root isolation of the
coefficients); (b) critical points of u along S: real roots of Res_q(C, n) in (0, 2), isolated exactly; a root is a
critical point on S iff n changes sign along S across its isolating interval (ball evaluation at the unique positive
root q(xi)); exactly two, both simple; (c) sign of du/dxi on the three arcs at xi = 1/4, 1, 7/4 (balls); (d) extent
(G4): u(1/100) > u2 and u(199/100) < u1 with enclosures of u1, u2; (e) the wedge (G5) is non-empty for Z > Zmin.
Every constant of an expression evaluated in balls is asserted to be dyadic (exact through lambdify).  The digits
printed in Example 3.6 (xi1 = 0.5101932..., u1 = 7.3687401..., xi2 = 1.5899709..., u2 = 10.1840291...,
Zmin = 12.4274584...) must be correct truncations of the enclosures.
Planted controls (must FAIL): --plant xi0: the left extent probe moved to xi = 1/2 (inside the arc where u < u2);
--plant graph: the cubic replaced by C + xi^3 q^2 (the graph property must then fail: a second sign change);
--plant third: the third resultant root (xi ~ 1.849, not on S) treated as a critical point (the count of two
critical points must fail).
usage: python3 -I second_exact.py [--plant xi0|graph|third]"""
import sys, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
from lib import runinfo as RI
PLANT = sys.argv[sys.argv.index('--plant') + 1] if '--plant' in sys.argv else None
def _fail_on_assert(t, v, tb):
    # a failed exact assertion is a failed check (reported as RESULT FAIL, not as a crash)
    import traceback; traceback.print_exception(t, v, tb)
    if issubclass(t, AssertionError):
        RI.finish(False, error='assertion failed: %r' % (v,), plant=PLANT)
sys.excepthook = _fail_on_assert
import sympy as sp, flint, json
from flint import arb, ctx as fctx
fctx.prec = 300
k = [sp.Integer(2),1,1,sp.Rational(1,4),sp.Rational(1,2),sp.Rational(1,8),16,4]
q,E,F,xi = sp.symbols('q E F xi', positive=True)
aa = k[6]*q*F; bb = k[2]*q*E
st = dict(M=aa/(k[0]*E), Mp=q, Mpp=bb/(k[4]*F), E=E, F=F, ME=aa/k[1], MpE=bb/k[3], MppF=bb/k[5], MpF=aa/k[7])
# check steady state of the 8 reactions
R=[('M','E','ME'),('ME',None,'Mp E'),('Mp','E','MpE'),('MpE',None,'Mpp E'),('Mpp','F','MppF'),('MppF',None,'Mp F'),('Mp','F','MpF'),('MpF',None,'M F')]
v=[k[0]*st['M']*st['E'],k[1]*st['ME'],k[2]*st['Mp']*st['E'],k[3]*st['MpE'],k[4]*st['Mpp']*st['F'],k[5]*st['MppF'],k[6]*st['Mp']*st['F'],k[7]*st['MpF']]
assert all(sp.simplify(x-v[0])==0 for x in (v[1],v[6],v[7])) and all(sp.simplify(x-v[2])==0 for x in (v[3],v[4],v[5]))
S = sum(st[s] for s in ['M','Mp','Mpp','ME','MpE','MppF','MpF']); K = st['E']+st['ME']+st['MpE']; P = st['F']+st['MppF']+st['MpF']
# X = MpF = xi; decoy lowers substrate and phosphatase totals by u: S = 25-u, K = 8, P = 15-u
Fx = sp.solve(sp.Eq(st['MpF'], xi), F)[0]
Ex = sp.solve(sp.Eq(K.subs(F,Fx), 8), E); assert len(Ex)==1; Ex=Ex[0]
sub={F:Fx, E:Ex}
C = sp.factor(sp.numer(sp.together((S-P).subs(sub) - 10)))
Cq = sp.Poly([f for f,m in sp.factor_list(C)[1] if f.has(q)][0], q)
if PLANT == 'graph':
    Cq = sp.Poly(Cq.as_expr() + xi**3 * q**2, q)
U = sp.together(15 - P.subs(sub))
print('constraint cubic in q:', Cq.as_expr()); print('E =',sp.simplify(Ex),' F =',Fx,' u =',sp.simplify(U))
out={}
# (a) graph property: for every xi in (0,2) exactly one positive root q. Coefficients of Cq as polys in xi:
coefs=[sp.factor(c) for c in Cq.all_coeffs()]; print('coefficients (q^3..q^0):',coefs)
# sign pattern on (0,2): check each coefficient has constant sign on (0,2) via exact root isolation
def sign_const(p):
    pp=sp.Poly(sp.expand(p),xi); rr=[r for r in pp.real_roots() if 0<r<2]
    return len(rr)==0, sp.sign(pp.eval(sp.Rational(1)))
signs=[sign_const(c) for c in coefs]; print('coefficient signs constant on (0,2), sign:',signs)
# Descartes: leading coefficient > 0 and constant coefficient < 0 on (0,2); the sequence (+,-,+,-) needs c2 < 0 < c1:
c2p=sp.Poly(sp.expand(coefs[1]),xi); c1p=sp.Poly(sp.expand(coefs[2]),xi)
neg2=[r for r in c2p.real_roots() if 0<r<2]; pos1=[r for r in c1p.real_roots() if 0<r<2]
print('roots of c2 in (0,2):',neg2,' roots of c1 in (0,2):',pos1)
# c2 < 0 exactly on (0,14/11); c1 > 0 exactly on ((33-sqrt129)/12, 2)
assert neg2==[sp.Rational(14,11)] and len(pos1)==1 and sp.N(pos1[0])>sp.Rational(14,11)
assert c2p.eval(sp.Rational(1))<0 and c1p.eval(sp.Rational(19,10))>0 and c1p.eval(sp.Rational(1))<0
graph_ok = signs[0]==(True,1) and signs[3]==(True,-1)
print('exactly one sign change for every xi in (0,2): ', graph_ok)
out['graph']=dict(const=graph_ok, c2_zero='14/11', c1_zero=str(pos1[0]))
# (b) critical points of u along S: n(xi) = U_xi C_q - U_q C_xi (numerator), Res_q(C, n) in xi
Ce=Cq.as_expr(); Un,Ud=sp.fraction(sp.together(U))
Nn=sp.numer(sp.together(sp.diff(U,xi)*sp.diff(Ce,q)-sp.diff(U,q)*sp.diff(Ce,xi)))
Rx=sp.Poly(sp.resultant(Ce,Nn,q),xi)
fl=sp.factor_list(Rx.as_expr())
cand=[]
for f,m in fl[1]:
    fp=sp.Poly(f,xi)
    if fp.degree()<1: continue
    for I in fp.intervals(eps=sp.Rational(1,10**40)):
        a,b=I[0]
        if b<=0 or a>=2: continue
        cand.append((a,b,m,fp))
print('resultant real roots in (0,2):',[(float(a),m) for a,b,m,fp in cand])
# ball arithmetic: unique positive root q(xi) at rational xi, enclosed by bisection with exact sign
def qroot(xv):
    p=sp.Poly(Ce.subs(xi,xv),q); rs=[I for I in p.intervals(eps=sp.Rational(1,10**60)) if I[0][1]>0]
    assert len(rs)==1, rs
    (a,b),m=rs[0]; assert m==1
    return a,b
def ball(a,b): 
    a=sp.Rational(a); b=sp.Rational(b)
    return arb(flint.fmpq(int(((a+b)/2).p),int(((a+b)/2).q)), float((b-a)/2)*1.0000001+1e-300) if a!=b else arb(flint.fmpq(int(a.p),int(a.q)))
def dyadic_ok(expr):
    # the ball evaluation below goes through sp.lambdify, whose printer turns a rational constant c into Python
    # arithmetic on ints and floats; that is exact only if every constant is a dyadic rational p/2^k with |p| < 2^53
    for c in expr.atoms(sp.Rational):
        d = int(c.q)
        if d & (d - 1) or abs(int(c.p)) >= 2 ** 53:
            return False
    return all(abs(int(c)) < 2 ** 53 for c in expr.atoms(sp.Integer))
def ev(expr,qb,xb):
    # evaluate a polynomial/rational expression in balls (constants asserted dyadic, so the evaluation is exact)
    assert dyadic_ok(expr), 'non-dyadic constant in ' + str(expr)[:80]
    return sp.lambdify((q,xi),expr,modules=[{}])(qb,xb)
def nsign(xv):
    a,b=qroot(xv); val=ev(Nn,ball(a,b),ball(xv,xv))
    assert not val.contains(0), val
    return 1 if val>0 else -1
folds=[]
for a,b,m,fp in cand:
    # does a positive point of S have n=0 at this xi? test n at the ends of the isolating interval
    sa,sb_=nsign(a),nsign(b)
    folds.append(dict(a=a,b=b,mult=m,genuine=(sa!=sb_)))
print('candidates genuine (sign change of n along S across isolating interval):',[(float(f['a']),f['genuine']) for f in folds])
gen=[f for f in folds if f['genuine'] or (PLANT == 'third' and float(f['a']) > 1.8)]
if not (len(gen)==2 and all(f['mult']==1 for f in gen)):
    RI.finish(False, error='critical points of u along S: %d (expected exactly two, simple)' % len(gen), plant=PLANT)
x1,x2=sorted(gen,key=lambda f:f['a'])
# du/dxi = n/(C_q * Ud^2 ...): sign of du/dxi relative to n: compute sign of factor C_q*Ud^2 at probes
dudxi=sp.diff(U,xi)-sp.diff(U,q)*sp.diff(Ce,xi)/sp.diff(Ce,q)
def dsign(xv):
    a,b=qroot(xv); val=ev(dudxi,ball(a,b),ball(xv,xv)); assert not val.contains(0); return 1 if val>0 else -1
probes=[sp.Rational(1,4),sp.Rational(1),sp.Rational(7,4)]
assert x1['b']<probes[1]<x2['a'] and probes[0]<x1['a'] and probes[2]>x2['b']
sg=[dsign(p) for p in probes]; print('sign du/dxi on the three arcs:',sg)
# extent: u at xi=1/100 and 199/100 versus enclosures of u1,u2
def uball(xa,xb):
    # enclose u over xi in [xa,xb] using q enclosure at both ends (q monotone not assumed: use hull of q roots at many points? use interval of q over [xa,xb] by isolating on endpoints and checking C_q !=0)
    a1,b1=qroot(xa); a2,b2=qroot(xb); lo=min(a1,a2); hi=max(b1,b2)
    return lo,hi
def uval(xv):
    a,b=qroot(xv); return ev(U,ball(a,b),ball(xv,xv))
# enclosure of u_i: xi_i in [a,b] tiny; q(xi) for xi in [a,b] lies between q(a), q(b) if q monotone there; check dq/dxi sign constant by C_q, C_xi balls on the box
def ufold(f):
    a,b=f['a'],f['b']; qa=qroot(a); qb=qroot(b); lo=min(qa[0],qb[0]); hi=max(qa[1],qb[1])
    Qb=ball(lo,hi); Xb=ball(a,b)
    dq=ev(-sp.diff(Ce,xi)/sp.diff(Ce,q),Qb,Xb); assert not dq.contains(0)   # q monotone on [a,b], so q([a,b]) within [lo,hi]
    return ev(U,Qb,Xb), ball(a,b)
u1,X1=ufold(x1); u2,X2=ufold(x2)
uL=uval(sp.Rational(1,2) if PLANT=='xi0' else sp.Rational(1,100)); uR=uval(sp.Rational(199,100))
print('xi1',X1.str(20),'u1',u1.str(20)); print('xi2',X2.str(20),'u2',u2.str(20)); print('u(1/100)',uL.str(10),' u(199/100)',uR.str(10))
ext = bool(uL>u2) and bool(uR<u1); print('extent (left arc reaches above u2, right arc below u1):',ext)
# window nonempty: Z > (xi2-xi1)/(xi2/u2 - xi1/u1)
Zmin=(X2-X1)/(X2/u2-X1/u1); print('wedge non-empty for Z >', Zmin.str(15))
out.update(dict(xi1=X1.str(25),u1=u1.str(25),xi2=X2.str(25),u2=u2.str(25),signs=sg,extent=ext,uL=uL.str(15),uR=uR.str(15),Zmin=Zmin.str(15),
  resultant_candidates=[(float(f['a']),f['genuine']) for f in folds]))
os.makedirs(os.path.join(ROOT,'out'),exist_ok=True); json.dump(out,open(os.path.join(ROOT,'out','second_exact.json'),'w'),indent=1)
def inside_printed(bl, s_):
    from fractions import Fraction as Fq
    f_ = Fq(s_); g_ = f_ + Fq(1, 10 ** len(s_.split('.')[1]))
    return bool(bl > arb(flint.fmpq(f_.numerator, f_.denominator))) and bool(bl < arb(flint.fmpq(g_.numerator, g_.denominator)))
PRINTED = (('xi1', X1, '0.5101932'), ('u1', u1, '7.3687401'), ('xi2', X2, '1.5899709'), ('u2', u2, '10.1840291'),
           ('Zmin', Zmin, '12.4274584'))
trunc = {n_: inside_printed(b_, s_) for n_, b_, s_ in PRINTED}
print('printed digits are correct truncations of the balls:', trunc)
ok=bool(out['graph']['const'] and sg==[-1,1,-1] and ext and all(trunc.values()))
RI.finish(ok, xi1=X1.str(12), u1=u1.str(12), xi2=X2.str(12), u2=u2.str(12), Zmin=Zmin.str(10), signs=sg, extent=ext, plant=PLANT)
