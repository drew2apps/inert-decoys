# Independent rebuild of p, r, D for X=M in DFC via explicit mass-action RHS differentiation.
import sympy as sp, json, sys
sp_names=['M','Mp','Mpp','E','F','ME','MpE','MppF','MpF']
x=sp.symbols('x0:9',positive=True); X=dict(zip(sp_names,x))
reacs=[('M E','ME'),('ME','Mp E'),('Mp E','MpE'),('MpE','Mpp E'),('Mpp F','MppF'),('MppF','Mp F'),('Mp F','MpF'),('MpF','M F')]
a,b=sp.symbols('a b',positive=True); flux=[a,a,b,b,b,b,a,a]
f=[0]*9
for (lhs,rhs),vj in zip(reacs,flux):
    mon=sp.Mul(*[X[s] for s in lhs.split()])
    k=vj/mon.subs({}) # rate constant chosen so that flux = vj at the reference point x
    kk=sp.Symbol('k_'+lhs.replace(' ','')+'_'+rhs.replace(' ',''))
    rate=kk*mon
    for s in lhs.split(): f[sp_names.index(s)]-=rate
    for s in rhs.split(): f[sp_names.index(s)]+=rate
Jx=sp.Matrix(9,9,lambda i,j: sp.diff(f[i],x[j]))
# substitute k = flux/monomial, then x = 1/h
h=sp.symbols('hM hMp hMpp hE hF hME hMpE hMppF hMpF',positive=True)
ks={}
for (lhs,rhs),vj in zip(reacs,flux):
    kk=sp.Symbol('k_'+lhs.replace(' ','')+'_'+rhs.replace(' ',''))
    ks[kk]=vj/sp.Mul(*[X[s] for s in lhs.split()])
J=Jx.subs(ks).subs({x[i]:1/h[i] for i in range(9)}).applyfunc(sp.simplify)
lam=sp.Symbol('lam')
cp=sp.Poly((lam*sp.eye(9)-J).det(method='berkowitz').expand(),lam)
co=[sp.expand(c) for c in cp.all_coeffs()]
assert len(co)==10 and all(c==0 for c in co[-3:])
p=co[:7]
hM=h[0]
r=[sp.expand(c.subs(hM,0)) for c in p]
D=[sp.expand(sp.cancel((pc-rc)/hM)) for pc,rc in zip(p,r)]
assert all(sp.expand(rc+hM*dc-pc)==0 for pc,rc,dc in zip(p,r,D))
assert all(sp.diff(dc,hM)==0 for dc in D)
json.dump({'r':[str(c) for c in r],'D':[str(c) for c in D],'p':[str(c) for c in p]},open('mine_DFC_M.json','w'))
print('terms r',[len(sp.Add.make_args(c)) for c in r],'D',[len(sp.Add.make_args(c)) for c in D])
