"""Second implementation: T expanded in the chart (own variable order), sliced in one variable, and the certificate
checked by forming R = 2T - S slice by slice in full."""
import sys, time, json, resource, flint
t0=time.time()
def say(*a): print(f'[{time.time()-t0:6.1f}s {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024}MB]',*a,flush=True)
d = MODEL_C; pn = d['pn']
cx = flint.fmpz_mpoly_ctx.get(tuple(pn), 'deglex')
cp = [cx.from_dict({tuple(m):int(v) for m,v in ck.items()}) for ck in d['c']]
assert cp[0] == 1
pos = lambda Q: cx.from_dict({m:v for m,v in zip(Q.monoms(),Q.coeffs()) if v>0})
P5p = pos(cp[5]); P6p = pos(cp[6]); N5p = P5p - cp[5]; N6p = P6p - cp[6]
# chart (own ordering of variables, different from study `no-hopf-reversible-certificate`'s)
nn = ('R1','R2','R3','R4','s','r','a','c','b4','b10','u3','v6','x9','y12')
ch = flint.fmpz_mpoly_ctx.get(nn, 'deglex'); g = dict(zip(nn, ch.gens())); one = ch.from_dict({(0,)*14:1})
img = {'a':g['a'],'b4':g['b4'],'b10':g['b10'],'c':g['c'],
       'e1':g['b10']*(one+g['R1'])*g['s'],'e4':g['b4']*(one+g['R4'])*g['s'],
       'f7':g['b4']*(one+g['R3'])*g['r'],'f10':g['b10']*(one+g['R2'])*g['r'],
       'u2':g['R1']*g['u3'],'u3':g['u3'],'v5':g['R2']*g['v6'],'v6':g['v6'],
       'x8':g['R3']*g['x9'],'x9':g['x9'],'y11':g['R4']*g['y12'],'y12':g['y12']}
sub = [img[n] for n in pn]
S_ = lambda Q: Q.compose(*sub, ctx=ch)
c = [S_(q) for q in cp]; P5 = S_(P5p); P6 = S_(P6p); N5 = S_(N5p); N6 = S_(N6p)
c0,c1,c2,c3,c4,c5,c6 = c
ok = True
def report(name, Q):
    global ok
    cf = Q.coeffs(); neg = sum(1 for x in cf if x<0)
    free = Q.subs({'R1':0,'R2':0,'R3':0,'R4':0})
    good = neg==0 and len(cf)>0 and not free.is_zero()
    ok &= good; say(f'{name}: {len(cf)} terms, {neg} negative, R-free part nonzero: {not free.is_zero()}  {"OK" if good else "FAIL"}')
for nm,Q in (('c1',c1),('c2',c2),('c3',c3),('c4',c4),('P5',P5),('N5',N5),('P6',P6),('N6',N6)): report(nm,Q)
report('N6P5-N5P6', N6*P5-N5*P6)
D2 = c1*c2 - c3; report('Delta2', D2)
D3 = c3*D2 - c1**2*c4 + c1*c5; report('Delta3', D3)
D4 = c4*(D3 - c1*c5) - c5*(c2*D2 - 2*c1*c4) - c5**2 + c1*c6*D2; report('Delta4', D4)
B1 = c3*D3 - c1*c5*D2 + c1**3*c6
B2 = P5*(c2*D2 - 2*c1*c4 + P5 + c5) - c1*P6*(c1*c2 - 2*c3); report('B2+', B2)
say('B1+ terms', len(B1), 'neg', sum(1 for x in B1.coeffs() if x<0))
del D2, D3
VS = SLICE_VAR; iv = nn.index(VS)
gv = ch.gens()[iv]
def sl(Q):
    out = {}; e = 0
    while not Q.is_zero():
        Q0 = Q.subs({VS:0})
        if not Q0.is_zero(): out[e] = Q0
        q, rem = divmod(Q - Q0, gv); assert rem.is_zero(); Q = q; e += 1
    return out
FA = [(1,sl(P5),sl(D4)), (-1,sl(P6),sl(B1)), (-1,sl(N5),sl(B2))]
del D4, B1, B2
degs = sorted({i+j for _,f,h in FA for i in f for j in h}); say('slices in', VS, ':', degs)
cert = json.load(open(CERT_PATH))
cv = cert['vars']; perm = [cv.index(n) for n in nn]
Sdict = {}
def add(m, v): Sdict[m] = Sdict.get(m,0)+v
badrow = 0
for row in cert['rows']:
    kk = int(row['k']); w=[row['w'][p] for p in perm]; dp=[row['dp'][p] for p in perm]; dm=[row['dm'][p] for p in perm]
    if kk <= 0 or dp == dm or min(w+dp+dm) < 0: badrow += 1
    add(tuple(x+2*y for x,y in zip(w,dp)), kk); add(tuple(x+2*y for x,y in zip(w,dm)), kk)
    add(tuple(x+y+z for x,y,z in zip(w,dp,dm)), -2*kk)
    nm = [row['neg_monomial'][p] for p in perm]
    if nm != [x+y+z for x,y,z in zip(w,dp,dm)]: badrow += 1
say('cert rows', len(cert['rows']), 'malformed rows', badrow, 'S monomials', len(Sdict))
ok &= badrow == 0
Sby = {}
for m,v in Sdict.items():
    if v: mm=list(m); e=mm[iv]; mm[iv]=0; Sby.setdefault(e,{})[tuple(mm)] = v
nT=0; nneg=0; nfail=0; freepos=None; nR0=0; negcoef_total=0; touched=0
zero = ch.from_dict({})
for j in degs:
    Tj = zero
    for sg,f,h in FA:
        for i in f:
            if j-i in h: Tj += sg*f[i]*h[j-i]
    nT += len(Tj)
    Sj = ch.from_dict(Sby.get(j,{}))
    Rj = 2*Tj - Sj                       # full exact subtraction on the slice
    cf = Rj.coeffs(); bad = sum(1 for x in cf if x<0); nfail += bad
    nneg += sum(1 for x in Tj.coeffs() if x<0)
    R0 = Rj.subs({'R1':0,'R2':0,'R3':0,'R4':0}); nR0 += len(Tj.subs({'R1':0,'R2':0,'R3':0,'R4':0}))
    if freepos is None and len(R0)>0:
        for idx in range(len(R0)):
            if R0.coefficient(idx) > 0: m=list(R0.monomial(idx)); m[iv]=j; freepos=tuple(m); break
    say(f'slice {VS}^{j}: T terms {len(Tj)}, T neg so far {nneg}, R=2T-S neg coeffs {bad}')
    del Tj, Rj, Sj, cf, R0
say('TOTAL T terms', nT, 'T negatives', nneg, 'T terms at R=0', nR0)
say('R = 2T - S negative coefficients:', nfail, '; positive R-free monomial of R:', dict(zip(nn,freepos)) if freepos else None)
ok &= nfail==0 and freepos is not None
say('ALL OK' if ok else 'FAILURE'); IMPL2_OK = ok
