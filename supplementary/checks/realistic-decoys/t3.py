import sys; sys.path.insert(0,__file__.rpartition("/")[0] or ".")
import sympy as sp, exact_core as E
x=E.state([160.37187437513293]*2+[88.86238162743398]); X='Mp_MAPKK'
P,R=E.PR(x,X)
pr,pi=E._eval_iw(P); rr,ri=E._eval_iw(R)
dr,di=sp.expand(-E.w*ri), sp.expand(E.w*rr)
A=sp.Poly(sp.expand(pr*dr+pi*di),E.w); B=sp.Poly(sp.expand(pi*dr-pr*di),E.w)
PA=A.quo(sp.Poly(E.w**min(m[0] for m in A.monoms()),E.w)); PB=B.quo(sp.Poly(E.w**min(m[0] for m in B.monoms()),E.w))
print(PA.degree(),PB.degree(), min(m[0] for m in A.monoms()), min(m[0] for m in B.monoms()))
w0=sp.Rational(545,100000); print('PA(w0)',float(PA.eval(w0)),'PB(w0)',float(PB.eval(w0)))
iv=sp.polys.polytools.intervals([PA,PB],inf=0)
print([(float(a),float(b),k) for (a,b),k in iv])
