"""Exact (rational) verification of a 2-contraction obstruction for the irreversible-binding DFC: a positive steady
state whose class Jacobian has two real eigenvalues with lambda1+lambda2 > 0 (so J^[2] has a positive eigenvalue)."""
import sys; sys.path.insert(0, __file__.rsplit("/",1)[0])
import json, sympy as sp, numpy as np
from fractions import Fraction
src=sys.argv[1] if len(sys.argv)>1 else 'obs'
if src=='obs':
    d=json.load(open('obs_seed1_irr1_span2.0.json'))
    h=min([h for h in d['hits'] if h['s2']>0.1], key=lambda h:h['eps'])
else:
    b=json.load(open(src))['best']; z=np.array(b[1]); free=[0,2,3,5,6,8,9,11]
    pp=np.zeros(12); pp[free]=10**z[:8]; h=dict(p=pp.tolist(),MpEF=(10**z[8:]).tolist())
q=lambda v: sp.Rational(Fraction(v).limit_denominator(10**6))
p=[q(v) if v>0 else sp.Integer(0) for v in h['p']]
Mp,E,F=[q(v) for v in h['MpEF']]
a1,b1,k1,a2,b2,k2,a3,b3,l2,a4,b4,l1=p
K1=(b1+k1)/a1; K2=(b2+k2)/a2; L2=(b3+l2)/a3; L1=(b4+l1)/a4
MpE=Mp*E/K2; MpF=Mp*F/L1; ME=l1*MpF/k1; M=ME*K1/E; MppF=k2*MpE/l2; Mpp=MppF*L2/F
x=[M,Mp,Mpp,E,F,ME,MpE,MppF,MpF]
X=sp.symbols('x0:9')
r=[a1*X[0]*X[3],b1*X[5],k1*X[5],a2*X[1]*X[3],b2*X[6],k2*X[6],a3*X[2]*X[4],b3*X[7],l2*X[7],a4*X[1]*X[4],b4*X[8],l1*X[8]]
Nm=sp.Matrix([[ -1,1,0, 0,0,0, 0,0,0, 0,0,1],[0,0,1,-1,1,0,0,0,1,-1,1,0],[0,0,0,0,0,1,-1,1,0,0,0,0],
              [-1,1,1,-1,1,1,0,0,0,0,0,0],[0,0,0,0,0,0,-1,1,1,-1,1,1],[1,-1,-1,0,0,0,0,0,0,0,0,0],
              [0,0,0,1,-1,-1,0,0,0,0,0,0],[0,0,0,0,0,0,1,-1,-1,0,0,0],[0,0,0,0,0,0,0,0,0,1,-1,-1]])
fvec=Nm*sp.Matrix(r); sub=dict(zip(X,x))
assert all(sp.simplify(e.subs(sub))==0 for e in fvec), 'not a steady state'
Jfull=fvec.jacobian(X).subs(sub)
# class coordinates s=(M,Mpp,ME,MpE,MppF,MpF)
idx=[0,2,5,6,7,8]
Phi=sp.zeros(9,6)
for c,s_ in enumerate(idx): Phi[s_,c]=1
for c in range(6): Phi[1,c]=-1
Phi[3,2]=Phi[3,3]=-1; Phi[4,4]=Phi[4,5]=-1
Pi=sp.zeros(6,9)
for c,s_ in enumerate(idx): Pi[c,s_]=1
Js=Pi*Jfull*Phi
lam=sp.symbols('lam'); cp=sp.Poly((Js-lam*sp.eye(6)).det(),lam)
rr=sp.Poly(cp,lam).intervals(eps=sp.Rational(1,10**9))
print('rates',p); print('Mp,E,F',Mp,E,F)
T=[sum(x[i] for i in (0,1,2,5,6,7,8)), E+ME+MpE, F+MppF+MpF]
print('totals S,E,F =',[float(t) for t in T],' E_T/S_T=',float(T[1]/T[0]),' F_T/S_T=',float(T[2]/T[0]))
print('real root isolating intervals of the class char poly:',[(float(a),float(b)) for (a,b),m in rr])
print('numeric eigenvalues',np.sort(np.linalg.eigvals(np.array(Js,dtype=float))))

lo=[a for (a,b),m in rr]; hi=[b for (a,b),m in rr]
print('real roots exactly isolated; lambda1 >=',float(lo[-1]),' lambda2 >=',float(lo[-2]),' => lambda1+lambda2 >=',float(lo[-1]+lo[-2]))
