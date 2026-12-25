import json,numpy as np; from scipy.integrate import solve_ivp; from mklib import *; from scan import scan; from near import kpoint
x0,k=kpoint('cert_pubtotals_026.json'); c=np.log10(x0[[0,3,4]]); _,pts=scan(k,n=56,lo=c.min()-3,hi=c.max()+3)
cand=[]
for p in pts:
    x=steady(*p[:3],k); ev=np.linalg.eigvals(classA(x,k)); r=ev.real.max()
    dist=np.abs(np.log10(totals(x)/[500,50,100])).max(); cand.append((dist,-r,p,ev[np.argmax(ev.real)]))
cand.sort(key=lambda c:c[0]); dmin=cand[0][0]; cand=[c for c in cand if c[0]<dmin+0.5]; cand.sort(key=lambda c:c[1])
dist,r,p,lam=cand[0]; r=-r; print('log10 distance of totals from published',round(dist,2)); xs=steady(*p[:3],k); print('chosen totals',totals(xs).round(1),'eig',lam,'period',2*np.pi/abs(lam.imag))
T=min(40/ r, 200*2*np.pi/abs(lam.imag)); xi=xs*(1+0.01*np.random.default_rng(0).standard_normal(11))
xi=xi-0  # keep totals: project perturbation onto class
d=xi-xs; d=B@(B.T@d); xi=xs+d
out={}
for name,kk in [('with rebinding (k15*)',k),('k15 = 0',np.where(np.arange(16)==15,0,k))]:
    s=solve_ivp(lambda t,y:rhs(y,kk),(0,T),xi,method='LSODA',jac=lambda t,y:jac(y,kk),rtol=1e-8,atol=1e-10,t_eval=np.linspace(0,T,4000))
    out[name]=dict(t=s.t.tolist(),Mpp=s.y[2].tolist()); print(name,s.status,'Mpp last-quarter range',np.ptp(s.y[2][3000:]).round(3),'final tot',totals(s.y[:,-1]).round(1))
json.dump(dict(totals=totals(xs).tolist(),lam=[lam.real,lam.imag],sim=out),open('sim.json','w'))
