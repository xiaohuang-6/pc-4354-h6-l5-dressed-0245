#!/usr/bin/env python3
"""Rigorous bound for the norm per site of the angular operators  O_c = K_1 - K_2 + D_11 - D_22  and  O_s = D_12 + D_21,
D_mn = sym( -2a [B^_m,J_n] + a^2 [B^_m,[H,B_n]] ),  for |a| <= A.     usage: angular.py A(in units 1/4096)

An operator sum over all translates is a sum of commutators of terms on bonds (B, J, hopping) and sites (U n_u n_d).  Commutators that have the same
support up to translation and reflection are collected, and each collected operator is bounded by its norm on at most six sites.  Norms of integer
Hermitian matrices are bounded by ||M|| <= (largest row sum of |M^k|)^(1/k), with M^k computed in integers."""
import sys,itertools,math
from fractions import Fraction as F
import check_dressed as ck
import numpy as np,scipy.sparse as sp
def st(p): return sorted({((a>>8)-64,((a>>1)&127)-64) for (P,Q) in p for a in P+Q})
def shift(p,v):
  d=(v[0]<<8)+(v[1]<<1); return {(tuple(a+d for a in P),tuple(a+d for a in Q)):c for (P,Q),c in p.items()}
def com(p,q):
  o={}
  for (P1,Q1),c in p.items():
    for (P2,Q2),e in q.items(): ck.mul(P1,Q1,P2,Q2,c*e,o); ck.mul(P2,Q2,P1,Q1,-c*e,o)
  return {k:v for k,v in o.items() if v}
def matrix(p):
  """integer matrix on the sites of p, by the Jordan-Wigner map"""
  orbs=[ck.orb(s,*x) for x in st(p) for s in(0,1)]; n=len(orbs); ix={o:i for i,o in enumerate(orbs)}; N=np.arange(1<<n,dtype=np.int64); R=[];C=[];V=[]
  for (P,Q),c in p.items():
    s=N.copy(); ok=np.ones(1<<n,bool); sg=np.ones(1<<n,np.int64)
    for a,cr in [(ix[q],0) for q in reversed(Q)]+[(ix[q],1) for q in reversed(P)]:
      ok&=((s>>a)&1)!=cr; par=np.zeros(1<<n,np.int64)
      for b in range(a): par^=(s>>b)&1
      sg*=1-2*par; s=s^(1<<a)
    R.append(s[ok]);C.append(N[ok]);V.append(c*sg[ok])
  return sp.csr_matrix((np.concatenate(V),(np.concatenate(R),np.concatenate(C))),shape=(1<<n,1<<n),dtype=np.int64)
memo={}
def norm(p,k=3):
  """rational upper bound of the operator norm of a Hermitian integer operator: ||M||^(2^k) <= largest row sum of |M^(2^k)|"""
  if not p: return F(0)
  x=st(p); key=tuple(sorted(shift(p,(-x[0][0],-x[0][1])).items()))
  if key in memo: return memo[key]
  M=matrix(p); assert (M!=M.T).nnz==0
  e=1
  for _ in range(k):
    if float(abs(M).sum(1).max())**2>=2.**62: break
    M=M@M; e*=2
  v=int(abs(M).sum(1).max()); r=F(math.ceil(v**(1/e)*1e6)+1,10**6)
  while r**e<v: r+=F(1,10**6)
  memo[key]=r; return r
def overlap(p,q): return sorted({(x-u,y-w) for x,y in st(p) for u,w in st(q)})
def pieces(U=8):
  """(||P_11||, ||P_12||, ||M_11||, ||M_12||) bounds; P_mn = sum_v [tau_v B_m, J_n], M_mn = sum_v [tau_v B_m, [H,B_n]]"""
  B=ck.poly([[g,[[0,s,*i],[0,1-s,*z],[1,1-s,*z],[1,s,*j]]] for s in(0,1) for i,j in(((0,0),(1,0)),((1,0),(0,0))) for g,z in((1,(1,0)),(-1,(0,0)))]); J=ck.poly([[g,[[0,s,*i],[1,s,*j]]] for s in(0,1) for g,i,j in((1,(0,0),(1,0)),(-1,(1,0),(0,0)))])
  sw=lambda p:ck.act(4,p); Bs=(B,sw(B)); Js=(J,sw(J)); r={}
  for n in(0,1):
    # [H,B_n] split by the bond of the hopping term (n) or the on-site term
    HB={}; full=ck.comH(Bs[n],U); S=set(st(Bs[n]))
    for (P,Q),c in full.items(): out=tuple(sorted(set(st({(P,Q):1}))-S)); HB.setdefault(out,{})[P,Q]=c
    for m in(0,1):
      r['P',m,n]=sum((norm(com(shift(Bs[m],v),Js[n])) for v in overlap(Js[n],Bs[m])),F(0)); r['M',m,n]=F(0); tot={}
      for out,q in HB.items():
        for v in overlap(q,Bs[m]): t=com(shift(Bs[m],v),q); r['M',m,n]+=norm(t,2); [tot.__setitem__(k,tot.get(k,0)+c) for k,c in t.items()]
      ck.need(ck.origin(tot)==ck.origin(ck.commute(Bs[m],full)),'the pieces do not add up to the commutator')
  return r
def bound(a4,r=None):
  """N(O_c)+N(O_s) for |a| <= a4/4096.  N(K_1-K_2) <= 2: the one-body matrix h of K_1-K_2 on a rectangle has tr h = 0 and tr h^2 <= 4 |rectangle|"""
  a=F(a4,4096); r=r or pieces(); return 2+2*a*(r['P',0,0]+r['P',1,1]+r['P',0,1]+r['P',1,0])+a*a*(r['M',0,0]+r['M',1,1]+r['M',0,1]+r['M',1,0])
if __name__=='__main__':
  r=pieces()
  for k,v in sorted(r.items()): print(k,float(v))
  for a4 in (100,150,170,200): print('|a| <= %d/4096: N(O_c)+N(O_s) <= %s'%(a4,ck.up(bound(a4,r),4)))
