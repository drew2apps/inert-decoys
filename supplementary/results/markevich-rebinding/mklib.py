"""Markevich 2004 ordered elementary model (BIOMD0000000026) from data/extraction.json.
Species: 0 M,1 Mp,2 Mpp,3 E=MAPKK,4 F=MKP3,5 ME,6 MpE,7 MppF,8 Mp_F_dep,9 MpF,10 M_F. Units nM, s.
Reactions (0-based) as in studies/markevich-oscillation-points: 15 is M+F->M_F (product rebinding, the 'dead-end-like' step)."""
import json, os, numpy as np
from fractions import Fraction
HERE=os.path.dirname(os.path.abspath(__file__))
D=json.load(open(os.path.join(HERE,'../../data/extraction.json')))['BIOMD0000000026']
R=D['reactions']; NS=11; NR=len(R)
KPUB=np.array([float(Fraction(r['k'])) for r in R])
N=np.zeros((NS,NR)); A=np.zeros((NR,NS))
for j,r in enumerate(R):
    for s,v in r['nu'].items(): N[int(s),j]=float(Fraction(v))
    for s,v in r['alpha'].items(): A[j,int(s)]=v
TOT0=dict(ERK=500.,MEK=50.,MKP3=100.)
# conservation laws
W=np.zeros((3,NS))
W[0,[0,1,2,5,6,7,8,9,10]]=1; W[1,[3,5,6]]=1; W[2,[4,7,8,9,10]]=1
assert np.abs(W@N).max()==0
# orthonormal basis of image of N (rank 8)
U,S,Vt=np.linalg.svd(N); B=U[:,:8]
def steady(M,E,F,k):
    """steady state from free M,E,F (arrays broadcast). Returns x (...,11)."""
    k=np.asarray(k)
    ME=k[0]*M*E/(k[1]+k[2])
    Mp=k[2]*ME*(k[12]+k[13])/(k[13]*k[11]*F)
    MpF=k[11]*Mp*F/(k[12]+k[13])
    MpE=k[3]*Mp*E/(k[4]+k[5])
    MppF=k[5]*MpE/k[8]
    Mpp=MppF*(k[7]+k[8])/(k[6]*F)
    Xd=(k[8]*MppF+k[10]*Mp*F)/k[9]
    MF=(k[13]*MpF+k[15]*M*F)/k[14]
    return np.stack(np.broadcast_arrays(M,Mp,Mpp,E,F,ME,MpE,MppF,Xd,MpF,MF),-1)
def rates(x,k): return k*np.prod(x[...,None,:]**A,-1)
def rhs(x,k): return rates(x,k)@N.T
def jac(x,k):
    """full Jacobian (...,11,11)"""
    v=rates(x,k)                       # (...,NR)
    dv=v[...,:,None]*A/np.where(x[...,None,:]>0,x[...,None,:],1)  # mass action: alpha*v/x
    return np.einsum('ij,...jk->...ik',N,dv)
def classA(x,k): return np.einsum('ia,...ij,jb->...ab',B,jac(x,k),B)
def totals(x): return x@W.T
