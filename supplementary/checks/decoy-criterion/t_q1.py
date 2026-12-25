"""Q1: generic symbolic identity + exact checks from reactions (own code)."""
import sys, random; sys.path.insert(0,'.')
from checklib import *
import sympy as S
l,kon,koff,z,xX=S.symbols('l kon koff z xX',positive=True)
for n in (2,3,4):
    J=S.Matrix(n,n,lambda i,j:S.Symbol('j%d%d'%(i,j)))
    # extended: variables (x_1..x_n, z, xz); binder on species 0 with free conc xX
    Je=S.zeros(n+2,n+2); Je[:n,:n]=J
    Je[0,0]+=-kon*z; Je[0,n]=-kon*xX; Je[0,n+1]=koff
    Je[n,0]=-kon*z; Je[n,n]=-kon*xX; Je[n,n+1]=koff
    Je[n+1,0]=kon*z; Je[n+1,n]=kon*xX; Je[n+1,n+1]=-koff
    chi=(l*S.eye(n+2)-Je).det(method='berkowitz')
    p=(l*S.eye(n)-J).det(method='berkowitz'); r=(l*S.eye(n-1)-J[1:,1:]).det(method='berkowitz')
    al=kon*z; be=kon*xX+koff
    print('generic n=%d: chi_ext - l[(l+b)p + a l r] =='%n, S.expand(chi-l*((l+be)*p+al*l*r)))
print('EFMs NINE  :', [e[0] for e in efms(parse(NINE_SP,NINE_RX)[0])])
print('EFMs NINE_R:', [e[0] for e in efms(parse(NINE_SP,NINE_R_RX)[0])])
# exact from reactions at random states, every species, both nets
rng=random.Random(24)
def rand_state(nets):
    N,Y=parse(NINE_SP,nets)
    E=efms(N)
    return N,Y,E
cnt=0; red=[]
for rx in (NINE_RX,NINE_R_RX):
    N,Y,E=rand_state(rx)
    for t in range(6):
        x=[Fr(rng.randint(1,30),rng.randint(1,30)) for _ in NINE_SP]
        cs=[Fr(rng.randint(1,30),rng.randint(1,30)) for _ in E]
        v=[sum(c*e[1][e[0].index(j)] for c,e in zip(cs,E) if j in e[0]) for j in range(len(rx))]
        J=jac(N,Y,v,x); p=berkowitz(J)
        for i,X in enumerate(NINE_SP):
            al=Fr(rng.randint(1,20),rng.randint(1,20)); be=Fr(rng.randint(1,20),rng.randint(1,20))
            kn=be/(2*x[i]); kf=be-kn*x[i]; zz=al/kn; xz=kn*x[i]*zz/kf
            sp2=NINE_SP+['Z',X+'Z']; rx2=rx+[X+'+Z>'+X+'Z',X+'Z>'+X+'+Z']
            N2,Y2=parse(sp2,rx2); v2=v+[kn*x[i]*zz,kf*xz]; x2=x+[zz,xz]
            assert all(sum(N2[a][b]*v2[b] for b in range(len(rx2)))==0 for a in range(11))
            chi=berkowitz(jac(N2,Y2,v2,x2)); r=berkowitz(minor(J,i))
            F=[0]+padd(padd([0]+p,[be*c for c in p]),[0]+[al*c for c in r])
            assert chi==F; cnt+=1
            # reduced bookkeeping: p = l^3 p_red, r = l^2 r_red, r_red(0) != 0 generic
            assert p[:3]==[0,0,0] and r[:2]==[0,0]
            red.append(r[2]!=0)
            # r_X = p|_{h_X=0}/l : scale column X of J by 0
            J0=[[ (0 if b==i else e) for b,e in enumerate(row)] for row in J]
            assert berkowitz(J0)==[0]+r
print('exact Q1 checks from reactions:',cnt,'; r_red(0)!=0 in',sum(red),'of',len(red))
