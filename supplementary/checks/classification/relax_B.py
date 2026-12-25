"""Independent recomputation of Part B: critical manifold, folds, slow flow, singular period T0, fast jumps.
Independent parametrisation: free Mp=q, F eliminated linearly from the phosphatase total, E from a cubic.
python3 -I relax_B.py"""
import mpmath as mp, numpy as np, json, sys
mp.mp.dps = 40
k = [2, 1, 1, mp.mpf(1)/4, mp.mpf(1)/2, mp.mpf(1)/8, 16, 4]
kon, koff, Zt = mp.mpf(1)/148, mp.mpf(1)/74, mp.mpf(16)
names = ['M','Mp','Mpp','E','F','ME','MpE','MppF','MpF']
R = [({'M':1,'E':1},{'ME':1}),({'ME':1},{'Mp':1,'E':1}),({'Mp':1,'E':1},{'MpE':1}),({'MpE':1},{'Mpp':1,'E':1}),
     ({'Mpp':1,'F':1},{'MppF':1}),({'MppF':1},{'Mp':1,'F':1}),({'Mp':1,'F':1},{'MpF':1}),({'MpF':1},{'M':1,'F':1})]
n, m = 9, 8
Nm = [[0]*m for _ in range(n)]; Ym = [[0]*n for _ in range(m)]
for j, (a, b) in enumerate(R):
    for s, c in a.items(): Nm[names.index(s)][j] -= c; Ym[j][names.index(s)] = c
    for s, c in b.items(): Nm[names.index(s)][j] += c
def state(q, E):
    F = (6 - 8*q*E)/(1 + 4*q)
    x = dict(M=8*q*F/E, Mp=q, Mpp=2*q*E/F, E=E, F=F, ME=16*q*F, MpE=4*q*E, MppF=8*q*E, MpF=4*q*F)
    return x
def ceq(q, E):
    F = (6 - 8*q*E)/(1 + 4*q)
    return 8*q*F/E + q + 2*q*E/F + 8*q*E + 4*q*F - E - mp.mpf(21)/4
def Eroots(q):
    # multiply ceq by E*F*(1+4q)^2: polynomial in E; get coefficients by sampling (degree <= 4)
    q = mp.mpf(q)
    pts = [mp.mpf(j) / 7 + mp.mpf(1)/13 for j in range(1, 7)]
    def P(E):
        F = (6 - 8*q*E)/(1 + 4*q)
        return ceq(q, E) * E * F * (1 + 4*q)**2
    # polynomial degree 3 in E; fit exactly with 5 points (degree<=4 check)
    V = mp.matrix([[e**d for d in range(5)] for e in pts[:5]]); y = mp.matrix([P(e) for e in pts[:5]])
    c = mp.lu_solve(V, y)
    c = [c[d] for d in range(5)]
    assert abs(c[4]) < mp.mpf(10)**(-mp.mp.dps+8), c
    rts = mp.polyroots([c[3], c[2], c[1], c[0]], maxsteps=200, extraprec=200)
    out = []
    for e in rts:
        if abs(mp.im(e)) < mp.mpf(10)**-25 and mp.re(e) > 0:
            e = mp.re(e); F = (6 - 8*q*e)/(1 + 4*q)
            if F > 0: out.append(e)
    return sorted(out)
def u_of(q, E):
    x = state(q, E); return 16 - (x['E'] + x['ME'] + x['MpE'])
def J_of(x):
    xv = [x[s] for s in names]
    v = [k[j]*mp.fprod([xv[i]**Ym[j][i] for i in range(n)]) for j in range(m)]
    J = mp.matrix(n, n)
    for i in range(n):
        for l in range(n):
            J[i, l] = mp.fsum(Nm[i][j]*v[j]*Ym[j][l]/xv[l] for j in range(m))
    return J
def charpoly(J):
    """Faddeev-LeVerrier: coefficients of det(lam - J), highest first."""
    nn = J.rows; Mk = mp.zeros(nn, nn); c = [mp.mpf(1)]; I = mp.eye(nn)
    for kk in range(1, nn + 1):
        Mk = J*Mk + c[-1]*I
        ck = -sum(( J*Mk)[i, i] for i in range(nn))/kk
        c.append(ck)
    return c
def redp(J):
    c = charpoly(J)
    p = c[:-3]   # reduced polynomial, degree 6 (three conservation laws)
    ev = mp.polyroots(p, maxsteps=400, extraprec=400)
    return ev, p
def info(q, E):
    x = state(q, E); u = u_of(q, E); ev, pc = redp(J_of(x))
    p0 = pc[-1]
    g = kon*x['MpE']*(Zt - u) - koff*u
    return dict(u=u, Mpp=x['Mpp'], p0=p0, nRp=sum(1 for z in ev if mp.re(z) > 0), maxre=max(mp.re(z) for z in ev), g=g)
if __name__ == '__main__':
    # sanity: example state q=1/4, E=2 lies on S with u=8
    print('example: ceq', mp.nstr(ceq(mp.mpf(1)/4, 2), 5), 'u', u_of(mp.mpf(1)/4, 2))
    qs = [mp.mpf(10)**(mp.mpf(j)/400) for j in range(-1600, 801)]
    pts = []
    for q in qs:
        for E in Eroots(q):
            pts.append((q, E))
    print('points on S:', len(pts))
    rows = []
    for q, E in pts:
        I = info(q, E)
        if 0 < I['u'] < 16:
            rows.append((float(q), float(E), float(I['u']), float(I['Mpp']), float(I['p0']), I['nRp'], float(I['maxre']), float(I['g'])))
    json.dump(rows, open('S_points.json', 'w'))
    print('rows with 0<u<16:', len(rows))
