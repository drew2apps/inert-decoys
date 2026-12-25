# Build reduced core p, clamped r and D (p = r + hX D) for X in DFC (irreversible) or DFC_R, exact.
import sympy as sp, pickle, sys, time
net=sys.argv[1]; Xn=sys.argv[2]
names=['M','Mp','Mpp','E','F','ME','MpE','MppF','MpF']
R=[({'M':1,'E':1},{'ME':1}),({'ME':1},{'Mp':1,'E':1}),({'Mp':1,'E':1},{'MpE':1}),({'MpE':1},{'Mpp':1,'E':1}),
   ({'Mpp':1,'F':1},{'MppF':1}),({'MppF':1},{'Mp':1,'F':1}),({'Mp':1,'F':1},{'MpF':1}),({'MpF':1},{'M':1,'F':1})]
a,b=sp.symbols('a b',positive=True)
v=[a,a,b,b,b,b,a,a]
if net=='DFC_R':
    us=sp.symbols('u1 u2 u3 u4',positive=True)
    # reverse of the 4 binding reactions; flux cone: forward binding flux = catalysis + u_i
    R=R+[(R[0][1],R[0][0]),(R[2][1],R[2][0]),(R[4][1],R[4][0]),(R[6][1],R[6][0])]
    v=[a+us[0],a,b+us[1],b,b+us[2],b,a+us[3],a]+list(us)
n=9;m=len(R)
N=sp.zeros(n,m);Y=sp.zeros(m,n)
for j,(a_,b_) in enumerate(R):
    for s,c in a_.items(): N[names.index(s),j]-=c; Y[j,names.index(s)]=c
    for s,c in b_.items(): N[names.index(s),j]+=c
hs=list(sp.symbols('hM hMp hMpp hE hF hME hMpE hMppF hMpF',positive=True))
J=N*sp.diag(*v)*Y*sp.diag(*hs)
lam=sp.symbols('lam')
t0=time.time()
co=[sp.expand(c) for c in J.charpoly(lam).all_coeffs()]
X=names.index(Xn); hX=hs[X]
assert all(sp.expand(c)==0 for c in co[-3:]), 'lambda^3 factor'
p=co[:-3]   # degree 6 reduced: p[0]=1 ... p[6]
p=[sp.expand(c) for c in p]
r=[sp.expand(c.subs(hX,0)) for c in p]
D=[sp.expand((pc-rc)/hX) for pc,rc in zip(p,r)]
assert all(sp.expand(rc+hX*dc-pc)==0 for pc,rc,dc in zip(p,r,D))
print(net,Xn,'built in',round(time.time()-t0,1),'s; terms r',[len(sp.Add.make_args(c)) for c in r],'D',[len(sp.Add.make_args(c)) for c in D])
vars_=[str(x) for x in hs if x!=hX]+['a','b']+([str(u) for u in us] if net=='DFC_R' else [])
pickle.dump({'vars':vars_,'r':[str(c) for c in r],'D':[str(c) for c in D],'p':[str(c) for c in p]},open(f'{net}_{Xn}.pkl','wb'))
