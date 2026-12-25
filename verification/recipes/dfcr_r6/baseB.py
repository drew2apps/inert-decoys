"""DFC_R polynomials in binding-flux variables (c0,c1,b1..b4), h*, chart variables s,u,v,sig; region chart of DFC (h-part identical)."""
import os, sys, flint
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
from lib import builder as _B
# r_k, D_k of DFC_R from builder 1 (decoy on M), rewritten in b1 = c0+c2, b2 = c1+c3, b3 = c1+c4, b4 = c0+c5 (hM column kept, zero)
_ctx0, _nm, _r0, _D0 = _B.build('DFC_R')
NAMES = ['c0', 'c1', 'b1', 'b2', 'b3', 'b4', 'hM'] + list(_nm[6:]); iM = NAMES.index('hM')
_bx = flint.fmpz_mpoly_ctx.get(tuple(NAMES), 'lex'); _g = _bx.gens()
_C2B = [_g[0], _g[1], _g[2] - _g[0], _g[3] - _g[1], _g[4] - _g[1], _g[5] - _g[0]] + list(_g[7:])
_d = {'r': [{tuple(int(x) for x in e): int(c) for e, c in p.compose(*_C2B, ctx=_bx).to_dict().items()} for p in _r0],
      'D': [{tuple(int(x) for x in e): int(c) for e, c in p.compose(*_C2B, ctx=_bx).to_dict().items()} for p in _D0]}
assert [len(p) for p in _d['r']] == [1, 11, 45, 89, 90, 39, 6] and [len(p) for p in _d['D']] == [0, 1, 10, 37, 64, 51, 19]
NEW=NAMES+['s','u','v','sig']
cx=flint.fmpz_mpoly_ctx.get(tuple(NEW),'lex'); G=dict(zip(NEW,cx.gens()))
ONE=cx.from_dict({tuple([0]*len(NEW)):1}); ZERO=cx.from_dict({})
def lift(p): return cx.from_dict({tuple(list(e)+[0,0,0,0]):c for e,c in p.items()})
r=[lift(p) for p in _d['r']]; D=[lift(p) for p in _d['D']]
def neg(p): return sum(1 for c in p.to_dict().values() if c<0)
def subst(p,var,num,den):
    j=NEW.index(var); dct=p.to_dict(); d=max((e[j] for e in dct),default=0)
    pn=[ONE]; pd=[ONE]
    for k in range(d): pn.append(pn[-1]*num); pd.append(pd[-1]*den)
    by={}
    for e,c in dct.items():
        e2=list(e); k=e2[j]; e2[j]=0; by.setdefault(k,{})[tuple(e2)]=c
    out=ZERO
    for k,dd in by.items(): out+=cx.from_dict(dd)*pn[k]*pd[d-k]
    return out,d
P,Q,e,f,m,q,y,z=[G[n] for n in ['hMp','hMpp','hE','hF','hME','hMpE','hMppF','hMpF']]
s,u,v,sig=G['s'],G['u'],G['v'],G['sig']; t_=sig
g1=P*Q*(e*z+f*z-m*y-m*z-y*z)+P*(e*f*z+e*y*z-2*f*m*y-f*m*z-m*y*z)+Q*(e*f*z-f*m*y-m*y*z)
g0=P*Q*(e*z+f*z+z*z)+P*e*f*z+Q*(e*f*z+e*z*z)
kap=P*Q*z+P*(f*z+y*z)+Q*f*z
nu=e*kap-g1
def chainA(p):
    p,_=subst(p,'hMpE',m*y*s,z); p,_=subst(p,'s',g0+sig,g1); p,_=subst(p,'hE',nu+v,kap); p,_=subst(p,'hMppF',f+u,ONE); return p
def chainB(p):
    p,_=subst(p,'hMpE',m*y*s,z)
    p,_=subst(p,'s',g0*(e+m)*u+g1*(e*f+2*e*z)*t_, g1*(e+m)*u*(1+t_))
    p,_=subst(p,'hE',m*(u+y+z)+v,z); p,_=subst(p,'hF',y+u,ONE); return p
NC=6
def cslices(p, key=lambda ce: ce):
    """split p by key(c-exponent tuple) -> dict key -> poly"""
    by={}
    for ex,c in p.to_dict().items(): by.setdefault(key(ex[:NC]),{})[ex]=c
    return {k:cx.from_dict(v) for k,v in by.items()}
