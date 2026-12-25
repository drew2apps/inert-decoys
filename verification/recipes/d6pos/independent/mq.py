# Near-fold small-frequency test on D6<0<r6: Psi-Psi0 = iw*P0/r6^2 - w^2*Mq/r6^3 + O(w^3), with
# P0 = r6*D5 - D6*r5, Mq = (r6*D4 - D6*r4)*r6 - P0*r5.  If P0>0 and Mq>0 at some state, then Psi-Psi0 is in Q2 for
# small w, i.e. M fires at stable states just below the fold h_M -> r6/|D6|.
import json, sympy as sp, numpy as np, sys
m=json.load(open('mine_DFC_M.json'))
VARS=['hMp','hMpp','hE','hF','hME','hMpE','hMppF','hMpF','a','b']; S=sp.symbols(VARS)
r=[sp.sympify(c) for c in m['r']]; D=[sp.sympify(c) for c in m['D']]
P0=sp.expand(r[6]*D[5]-D[6]*r[5]); Mq=sp.expand((r[6]*D[4]-D[6]*r[4])*r[6]-P0*r[5])
neg=lambda e: sum(1 for t in sp.Add.make_args(e) if t.as_coeff_Mul()[0]<0)
print('P0 terms',len(sp.Add.make_args(P0)),'neg',neg(P0),' Mq terms',len(sp.Add.make_args(Mq)),'neg',neg(Mq))
f=sp.lambdify(S,[P0,Mq,r[6],D[6]],'numpy')
rng=np.random.default_rng(int(sys.argv[1])); N=int(sys.argv[2]); sc=float(sys.argv[3])
cnt=0; pos=0; mx=-1e300
for _ in range(N):
    x=np.exp(rng.uniform(-sc,sc,10)); P0v,Mqv,r6v,D6v=f(*x)
    if D6v<0<r6v:
        cnt+=1
        if P0v>0 and Mqv>0: pos+=1
print('region samples',cnt,'P0>0 & Mq>0:',pos)
json.dump({'P0':str(P0),'Mq':str(Mq)},open('mq_polys.json','w'))
