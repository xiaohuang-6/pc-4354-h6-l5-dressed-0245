#!/usr/bin/env python3
"""Exact check of upper bounds kappa on the dressed kinetic density Q (as in check_dressed.py) in states with two chemical potentials, one for each
spin: H - mu_u N_u - mu_d N_d, hopping 1, U = 8, for all (T, mu_u, mu_d) in the cells of a cover.          usage: check_field.py CERTDIR [CERTDIR ..]

Symmetries used: translations, D4, complex conjugation, spin rotations about the z axis.  No spin flip, no other spin rotations.
Dropping spin >= 2: P(A) = (average of 1+3cos(theta) over all rotations of A) keeps the parts of spin 0 and 1 (S_z = 0) and removes the rest; |P(A)| <= 5/3 |A|.
All squares and expressions used have spin <= 1, which load_ops tests, and [H,A] may be replaced by [H,P(A)], so P applied to the identity bounds the rest by 5/3 sum |r_m|.
File f_*.npz: strip [T1,T2]; vertices v_1..v_n in the plane (mu_u,mu_d); directions in which the cell is unbounded; energy-entropy vectors E{q} with a
spin label (0 up, 1 down), the same at all vertices; for each c = 2v+t (vertex v, temperature T_{t+1}) squares R{c}_{q} and multipliers lam{c}.
At each c the program verifies in integers   -Q = sum of squares + sum of energy-entropy expressions + sum_A lam_A [H,A] + r_1 + sum_m r_m m   modulo
translations, D4, complex conjugation and operators of total spin >= 2 (see spin_reduction), and kappa_c = -r_1 + (5/3) sum |r_m|.
An operator of the 'eeb' blocks changes N_u by -ch and leaves N_d; its spin-flipped image changes N_d.  The expression for spin s contains +ch mu_s P+P, so it is
affine in (T,mu_u,mu_d), and a cell may be unbounded towards mu_s = -infinity (+infinity) if all its expressions for spin s have ch = +1 (-1).
Cover: the plane is reduced to mu_u >= mu_d, mu_u + mu_d <= 8 by spin flip and by the particle-hole map."""
import sys,os,json,time,math,glob,numpy as np
from fractions import Fraction as F
if not __debug__: sys.exit('do not run with -O')
LIM=9                                                           # largest coordinate in ops.json; keys hold coordinates up to 63, see orb and the test in canon
t0=time.time(); SH=34; QB=24; QC=1<<QB; AQ=4096
class Bad(Exception): pass
def need(c,msg):
  if not c: raise Bad(msg)
PI_HI=F(314159266,10**8); PI_LO=F(314159265,10**8)               # PI_LO < pi < PI_HI
def down(x,d=6): n=math.floor(F(x)*10**d); return '-'*(n<0)+f'{abs(n)//10**d}.{abs(n)%10**d:0{d}d}'     # decimal number <= x; every printed bound is rounded to the safe side
def up(x,d=6): n=math.ceil(F(x)*10**d); return '-'*(n<0)+f'{abs(n)//10**d}.{abs(n)%10**d:0{d}d}'         # decimal number >= x
def finite(z,name,n):
  """n finite real numbers from a file, as fractions"""
  v=z[name]; need(v.dtype.kind in 'fiu' and v.shape==(n,) and bool(np.isfinite(v).all()),name); return [F(float(x)).limit_denominator(10**6) for x in v]
def main(run):
  """any error means that nothing is accepted; texts from files are printed escaped"""
  try: quadrature(); run()
  except Bad as e: print('REJECTED:',ascii(str(e))[1:-1]); sys.exit(1)
  except Exception as e: print('REJECTED: damaged input,',type(e).__name__,ascii(str(e)[:200])); sys.exit(1)
# ---------------------------------------------------------------- algebra.  orbital = ((x+64)<<8 | (y+64)<<1 | spin); monomial = (P,Q): c+_P0 c+_P1 .. c_Q0 c_Q1 ..
D4=[(1,0,0,1),(-1,0,0,1),(1,0,0,-1),(-1,0,0,-1),(0,1,1,0),(0,-1,1,0),(0,1,-1,0),(0,-1,-1,0)]
orb=lambda s,x,y:((x+64)<<8)|((y+64)<<1)|s
def rot(o,g): a,b,c,d=D4[g]; x=(o>>8)-64; y=((o>>1)&127)-64; return ((a*x+b*y+64)<<8)|((c*x+d*y+64)<<1)|(o&1)
def srt(l):
  """sorted tuple and sign of the permutation; sign 0 for a repeated entry"""
  l=list(l); s=1
  for i in range(1,len(l)):
    j=i
    while j and l[j]<l[j-1]: l[j],l[j-1]=l[j-1],l[j]; s=-s; j-=1
    if j and l[j]==l[j-1]: return None,0
  return tuple(l),s
def mul(P1,Q1,P2,Q2,c,out):
  """out += c (c+_P1 c_Q1)(c+_P2 c_Q2), by moving the annihilators Q1 one at a time through c+_P2: c_q c+_p = delta - c+_p c_q"""
  st=[(P2,(),c)]                                              # c_Q1 c+_P2 = sum c+_P c_Q
  for q in reversed(Q1):
    nw=[]
    for P,Q,v in st:
      if q in P: i=P.index(q); nw.append((P[:i]+P[i+1:],Q,-v if i&1 else v))
      nw.append((P,(q,)+Q,-v if len(P)&1 else v))
    st=nw
  for P,Q,v in st:
    A,s=srt(P1+P)
    if s:
      B,t=srt(Q+Q2)
      if t: k=(A,B); out[k]=out.get(k,0)+v*s*t
def flips(p): 
  o={}
  for (P,Q),c in p.items(): A,s=srt([a^1 for a in P]); B,t=srt([a^1 for a in Q]); o[A,B]=s*t*c
  return o
def lower(p):
  """[S-,p], S- = sum c+_d c_u:  c+_u -> c+_d,  c_d -> -c_u"""
  o={}
  for (P,Q),c in p.items():
    for i,a in enumerate(P):
      if not a&1:
        A,s=srt(P[:i]+(a^1,)+P[i+1:])
        if s: o[A,Q]=o.get((A,Q),0)+s*c
    for i,a in enumerate(Q):
      if a&1:
        B,s=srt(Q[:i]+(a^1,)+Q[i+1:])
        if s: o[P,B]=o.get((P,B),0)-s*c
  return {k:v for k,v in o.items() if v}
def poly(p):                                                   # file format: list of [coefficient, [[0 creation|1 annihilation, spin, x, y],..]]
  need(type(p) is list and p,'polynomial'); out={}
  for t in p:
    need(type(t) is list and len(t)==2 and type(t[0]) is int and abs(t[0])<=1000,'term'); m=t[1]; need(type(m) is list and len(m)<=6,'monomial')
    for o in m: need(type(o) is list and len(o)==4 and all(type(v) is int for v in o) and o[0] in(0,1) and o[1] in(0,1) and abs(o[2])<=LIM and abs(o[3])<=LIM,'operator')
    need([o[0] for o in m]==sorted(o[0] for o in m),'creation operators first')
    A,s=srt([orb(*o[1:]) for o in m if o[0]==0]); B,u=srt([orb(*o[1:]) for o in m if o[0]==1])
    if s*u: out[A,B]=out.get((A,B),0)+s*u*t[0]
  out={k:v for k,v in out.items() if v}; need(out,'zero operator'); return out
def act(g,p):
  o={}
  for (P,Q),c in p.items(): A,s=srt([rot(a,g) for a in P]); B,t=srt([rot(a,g) for a in Q]); o[A,B]=o.get((A,B),0)+s*t*c
  return o
def adj(p): 
  o={}
  for (P,Q),c in p.items(): A,s=srt(Q[::-1]); B,t=srt(P[::-1]); o[A,B]=s*t*c
  return o
def comH(p,U):
  """[H,p], H = - sum hopping + U sum n_u n_d; only terms that share a site with p contribute"""
  o={}
  for (P,Q),c in p.items():
    S={(a>>8,(a>>1)&127) for a in P+Q}; hb=set()
    for x,y in S:
      for w in((x+1,y),(x-1,y),(x,y+1),(x,y-1)): hb|={((x,y),w),(w,(x,y))}
    for (x,y),(u,v) in hb:
      for s in(0,1): a=((x<<8)|(y<<1)|s,);b=((u<<8)|(v<<1)|s,); mul(a,b,P,Q,-c,o); mul(P,Q,a,b,c,o)
    for x,y in S: a=((x<<8)|(y<<1),(x<<8)|(y<<1)|1); mul(a,a[::-1],P,Q,U*c,o); mul(P,Q,a,a[::-1],-U*c,o)      # c+_u c+_d c_d c_u = n_u n_d
  return {k:v for k,v in o.items() if v}
ids={}; mons=[]; memo={}
def canon(m):
  """(index of the symmetry orbit, sign); index -1 if the expectation value is zero by symmetry or by charge"""
  P,Q=m; assert all(32<=(o>>8)<=96 and 32<=((o>>1)&127)<=96 for o in P+Q),'coordinate too large for the key'   # |x|,|y| <= 32: far from the limit 63 of orb
  if m==((),()): 
    if m not in ids: ids[m]=len(mons); mons.append(m)
    return ids[m],1
  a=min(o>>8 for o in P+Q)-64; b=min((o>>1)&127 for o in P+Q)-64; d=(a<<8)+(b<<1); k=(tuple(o-d for o in P),tuple(o-d for o in Q)); r=memo.get(k)
  if r is not None: return r
  if len(P)!=len(Q) or sum(o&1 for o in P)!=sum(o&1 for o in Q): r=(-1,0); memo[k]=r; return r
  best=None; bs=0; zero=False
  for hc in(0,1):
    A,B=(P,Q) if not hc else (Q[::-1],P[::-1])
    for g in range(8):
      A1=[rot(o,g) for o in A]; B1=[rot(o,g) for o in B]; a=min(o>>8 for o in A1+B1)-64; b=min((o>>1)&127 for o in A1+B1)-64; d=(a<<8)+(b<<1)
      for f in(0,):
        A2,s=srt([(o-d)^f for o in A1]); B2,t=srt([(o-d)^f for o in B1]); q=(A2,B2)
        if best is None or q<best: best,bs,zero=q,s*t,False
        elif q==best and s*t!=bs: zero=True
  if zero: r=(-1,0)
  else:
    if best not in ids: ids[best]=len(mons); mons.append(best)
    r=(ids[best],bs)
  memo[k]=r; return r
def collect(d):
  o={}
  for m,c in d.items():
    if c:
      i,s=canon(m)
      if s: o[i]=o.get(i,0)+c*s
  return o
def pairs(L,Rg,chi,swap=False):
  """entries (i,j,id,coef) of sum_g chi(g) L_i g(R_j)   (or g(R_j) L_i)"""
  I=[];J=[];K=[];V=[]
  for i,l in enumerate(L):
    for j,rg in enumerate(Rg):
      d={}
      for ch,r in zip(chi,rg):
        for (P1,Q1),c in l.items():
          for (P2,Q2),e in r.items():
            if swap: mul(P2,Q2,P1,Q1,ch*c*e,d)
            else: mul(P1,Q1,P2,Q2,ch*c*e,d)
      for k,v in collect(d).items():
        if v: I.append(i);J.append(j);K.append(k);V.append(v)
  return [np.array(v,np.int64) for v in(I,J,K,V)]

def commute(p,q):
  """sum over translations v of [p, tau_v q], up to a common translation"""
  st=lambda r:{((a>>8),(a>>1)&127) for (P,Q) in r for a in P+Q}; o={}; mv=lambda t,d:tuple(a+d for a in t)
  for v in {(x-u,y-w) for x,y in st(p) for u,w in st(q)}:
    d=(v[0]<<8)+(v[1]<<1)
    for (P1,Q1),c in p.items():
      for (P2,Q2),e in q.items(): A,B=mv(P2,d),mv(Q2,d); mul(P1,Q1,A,B,c*e,o); mul(A,B,P1,Q1,-c*e,o)
  return {k:v for k,v in o.items() if v}
def holes(p):
  """image under c_x -> (-1)^(x1+x2) c+_x, normal ordered"""
  o={}
  for (P,Q),c in p.items(): mul((),P,Q,(),c*(-1)**sum((a>>8)+((a>>1)&127) for a in P+Q),o)
  return {k:v for k,v in o.items() if v}
def origin(p):
  """each monomial translated to a standard place, equal ones added"""
  o={}
  for (P,Q),v in p.items():
    if P+Q: d=(min(a>>8 for a in P+Q)<<8)+(min((a>>1)&127 for a in P+Q)<<1); P,Q=tuple(a-d for a in P),tuple(a-d for a in Q)
    o[P,Q]=o.get((P,Q),0)+v
  return {k:v for k,v in o.items() if v}
def dressed(U=8):
  """polynomials K_1, [B^,J], [B^,[H,B]]"""
  B=poly([[g,[[0,s,*i],[0,1-s,*z],[1,1-s,*z],[1,s,*j]]] for s in(0,1) for i,j in(((0,0),(1,0)),((1,0),(0,0))) for g,z in((1,(1,0)),(-1,(0,0)))])
  need(adj(B)==B,'B is not Hermitian'); J=poly([[g,[[0,s,*i],[1,s,*j]]] for s in(0,1) for g,i,j in((1,(0,0),(1,0)),(-1,(1,0),(0,0)))])
  K=poly([[1,[[0,s,*i],[1,s,*j]]] for s in(0,1) for i,j in(((0,0),(1,0)),((1,0),(0,0)))]); r=(K,commute(B,J),commute(B,comH(B,U))); need(all(origin(holes(p))==origin(p) for p in r),'not invariant under particles <-> holes'); return r
def load_ops(DIR):
  z=json.load(open(os.path.join(DIR,'ops.json')),parse_constant=lambda c:need(False,'NaN or infinity in ops.json')); U=z['U']; need(U==8,'U'); out=[]; M=[np.array(D4[a]).reshape(2,2) for a in range(8)]
  for b in z['blocks']:
    need(b['kind'] in('sos','eeb'),'kind'); H=b['H']; g=[h[0] for h in H]; ch=dict(map(tuple,H)); need(len(set(g))==len(g) and 0 in g and all(type(a) is int and 0<=a<8 and c in(1,-1) for a,c in H),'group')
    for a in g:
      for c in g: e=next(i for i in range(8) if (M[i]==M[a]@M[c]).all()); need(e in ch and ch[e]==ch[a]*ch[c],'not a group with a character')
    ops=[poly(p) for p in b['ops']]; cnt=lambda l,s_:sum(1 for a in l if a&1==s_); q={(cnt(P,0)-cnt(Q,0),cnt(P,1)-cnt(Q,1)) for p in ops for P,Q in p}; need(len(q)==1,'charge'); q=q.pop(); L=[adj(p) for p in ops]; Rg=[[act(a,p) for a in g] for p in ops]; chi=[ch[a] for a in g]
    sz=q[0]-q[1]; need(abs(sz)<=2,'spin'); need(not any(lower(p) if sz<=0 else flips(lower(flips(p))) for p in ops),'not of pure spin')     # extreme weight: spin |sz|/2, so P+P has spin <= |sz| and the sums below have no part of spin >= 2
    e=dict(kind=b['kind'],n=len(ops),q=q,G=pairs(L,Rg,chi),two=q[0]!=q[1])     # change of (N_u, N_d); two: the spin-flipped block is different
    if abs(q[0]-q[1])==2:                                       # triplets: 4 P+P + (S-P)+(S-P), for every matrix a sum of squares
      l=[lower(p) if q[0]>q[1] else flips(lower(flips(p))) for p in ops]; need(all(l),'lowered operator'); G2=pairs([adj(p) for p in l],[[act(a,p) for a in g] for p in l],chi); G1=e['G']; e['G']=[np.concatenate([G1[t],G2[t]]) for t in range(3)]+[np.concatenate([4*G1[3],G2[3]])]
    if b['kind']=='eeb': need(q in((-1,0),(1,0)),'charge of an energy-entropy block'); e['ch']=-q[0]; C=[comH(p,U) for p in ops]; e['C']=pairs(L,[[act(a,p) for a in g] for p in C],chi); e['R']=pairs(L,Rg,chi,True)
    out.append(e); print(f"  block {len(out)}/{len(z['blocks'])} {e['kind']} {e['n']} operators, {len(mons)} moments t={time.time()-t0:.0f}s",file=sys.stderr,flush=True)
  st=[]
  for m in z['stationary']: p=poly([[1,m]]); need(all(len(P)==len(Q) and sum(a&1 for a in P)==sum(a&1 for a in Q) for P,Q in p),'neutral operators only'); st.append(collect(comH(p,U)))
  D_=dressed(U); need(not any(lower(p) or lower(flips(p)) for p in D_),'Q is not a singlet'); D_=[collect(p) for p in D_]          # [S-,p] = 0 and, by spin flip, [S+,p] = 0
  for e in out:
    if e['two']: e['F']={k:flip_entries(e[k]) for k in('G','C','R') if k in e}
  return out,st,D_
def flip_entries(e):
  """entries of the block with all spins exchanged"""
  I,J,K,V=e; ks=np.unique(K); to=np.zeros(ks.max()+1 if len(ks) else 1,np.int64); sg=to.copy()
  for k in ks.tolist(): (A,B),c=next(iter(flips({mons[k]:1}).items())); i,s=canon((A,B)); need(s!=0,'flip'); to[k]=i; sg[k]=s*c
  return [I,J,to[K],V*sg[K]]
# ---------------------------------------------------------------- spin >= 2: ad_{S+}^2 A for S_z(A) = -2 has no part of spin 0 or 1; S+ = sum c+_u c_d
def spin_reduction():
  piv={}; seen=set(); k=0
  def red(r):
    r={a:F(b) for a,b in r.items() if b}; o={}
    while r:
      a=max(r); f=r.pop(a)
      if a in piv:
        for c,d in piv[a].items():
          t=r.get(c,0)+f*d
          if t: r[c]=t
          else: r.pop(c,None)
      else: o[a]=f
    return o
  while k<len(mons):
    P,Q=mons[k]; k+=1; fl=[i for i in range(len(P)) if not P[i]&1]+[len(P)+i for i in range(len(Q)) if Q[i]&1]
    for i,i2 in ((a,b) for a in fl for b in fl if a<b):          # lower two spins to get A with S_z = -2
      l=list(P+Q); l[i]^=1; l[i2]^=1; A,s=srt(l[:len(P)]); B,t=srt(l[len(P):])
      if not s*t: continue
      a=min(o>>8 for o in A+B)-64; b=min((o>>1)&127 for o in A+B)-64; d=(a<<8)+(b<<1); A=tuple(o-d for o in A);B=tuple(o-d for o in B)
      if (A,B) in seen: continue
      seen.add((A,B)); r={}; n=len(A); up_=[(j,1) for j in range(n) if A[j]&1]+[(n+j,-1) for j in range(len(B)) if not B[j]&1]
      for x,(j1,s1) in enumerate(up_):
        for j2,s2 in up_[x+1:]:
          l=list(A+B); l[j1]^=1; l[j2]^=1; A2,s=srt(l[:n]); B2,t=srt(l[n:])
          if s*t:
            q,u=canon((A2,B2))
            if u: r[q]=r.get(q,0)+s1*s2*s*t*u
      r=red(r)
      if r: a=max(r); f=r.pop(a); piv[a]={c:-d/f for c,d in r.items()}
  return [red({i:1}) for i in range(len(mons))]
# ---------------------------------------------------------------- the quadrature: ln(1/r) + ETA >= W0(1-r) + sum W_j(1-r)/(1-S_j+S_j r)
NODES=[(68017262110716296804891,112042129608723518830747),(217897625985930322468173,183835679917660287067516),(426297125152415358408451,227590891079414246438484),(661468146166783212908926,236690851737891319364374),(887605640259542311525706,209757573115421251154333),(1070287351279453395563876,150902896865139536713714),(1181749908939774687889701,69216331358900434282223)]
S_=[F(a,1<<80) for a,_ in NODES]; W_=[F(b,1<<80) for _,b in NODES]; W0=F(1,64); ETA=F(1,10**9)
def quadrature():
  """phi(r) = -ln r - W0(1-r) - sum W_j(1-r)/D_j, D_j = 1-S_j+S_j r; phi' = N(r)/(r prod D_j^2), N = -prod D^2 + r(W0 prod D^2 + sum_j W_j prod_{i!=j} D_i^2)"""
  need(all(0<s<1 for s in S_) and min(W_+[W0])>0 and abs(sum(W_)+W0-1)<F(1,10**9),'nodes')
  pm=lambda a,b:[sum(a[i]*b[k-i] for i in range(len(a)) if 0<=k-i<len(b)) for k in range(len(a)+len(b)-1)]
  def N(a,b,c,d):                                              # coefficients in t of (c+dt)^15 N((a+bt)/(c+dt))
    D=[[(1-s)*c+s*a,(1-s)*d+s*b] for s in S_]; full=[F(1)]
    for q in D: full=pm(full,pm(q,q))
    r=[F(0)]*16
    for k,v in enumerate(pm(full,[F(c),F(d)])): r[k]-=v
    for k,v in enumerate(pm(full,[F(a),F(b)])): r[k]+=W0*v
    for j,w in enumerate(W_):
      p=[F(1)]
      for i,q in enumerate(D):
        if i!=j: p=pm(p,pm(q,q))
      for k,v in enumerate(pm(pm(p,[F(a),F(b)]),pm([F(c),F(d)],[F(c),F(d)]))): r[k]+=w*v
    return r
  need(all(v>=0 for v in N(F(5,4),1,1,0)) and all(v<=0 for v in N(F(3,4),0,1,1)),'derivative')   # increasing for r >= 5/4, decreasing for r <= 3/4
  m=[sum(W_)+W0]+[sum(w*s**k for s,w in zip(S_,W_)) for k in range(1,40)]                      # |1-r| <= 1/4: phi = sum_k (1/k - m_{k-1})(1-r)^k
  need(sum(abs(F(1,k)-m[k-1])/F(4)**k for k in range(1,41))+2*F(1,4)**41/(1-F(1,4))<=ETA,'eta')
# ---------------------------------------------------------------- one cell
def exp_up(x):
  """rational upper bound of e^x"""
  need(abs(x)<=12,'x'); y=abs(x)/16; s=t=F(1)
  for k in range(1,16): t=t*y/k; s+=t
  lo=s**16; hi=(s+2*t*y/16)**16; r=hi if x>=0 else 1/lo; return F(math.ceil(r*(1<<60)),1<<60)       # y <= 3/4: the rest of the series is below 2 t y/16
def gram(R):
  a=R>>17; b=R-(a<<17); m=a.T@b; O=lambda v:v.astype(object); return (O(a.T@a)<<34)+(O(m+m.T)<<17)+O(b.T@b)      # R^T R, all sums below 2^63
def contract(e,Y,n):
  """sum over the entries (i,j,k,v) of Y_ij v into place k; Y has Python integers, split into 30-bit parts"""
  I,J,K,V=e; o=np.zeros(n,object)
  if not len(V): return o
  need(int(abs(V).sum())<2**31,'integer range'); sg=np.where(Y<0,-1,1).astype(np.int64); A=abs(Y); sh=0
  while A.any(): v=np.zeros(n,np.int64); np.add.at(v,K,((A&(2**30-1)).astype(np.int64)*sg)[I,J]*V); o=o+v.astype(object)*(1<<sh); A=A>>30; sh+=30
  return o
def part(e,k,s): return e[k] if s==0 else e['F'][k]
def eeb(e,s,R,x,T,mu,n):
  """coefficients (times 2^(2 SH + QB), rounded up) of the energy-entropy expression at (T,mu) for the vectors f = R[:,0], z_j = R[:,j]"""
  need(R.shape[1] in(1,1+len(S_)),'shape'); ex=exp_up(x); up=lambda v:math.ceil(v*QC); Y=gram(R[:,0]); YC=Y*QC; m=e['ch']*mu
  if R.shape[1]==1: YG=Y*up(m-T*(1+x-ETA)); YR=Y*up(T*ex)          # one vector: u ln(u/v) >= (1+x)u - e^x v, weakened by eta
  else:
    YG=Y*up(m-T*(x-ETA+W0)); YR=Y*up(T*W0*ex)
    for j in range(len(S_)): Zj=gram(R[:,1+j]); YG=YG+gram(R[:,0]-R[:,1+j])*up(T*W_[j]/S_[j])+Zj*up(-T*W_[j]); YR=YR+Zj*up(T*W_[j]*ex)
  return contract(part(e,'C',s),YC,n)+contract(part(e,'G',s),YG,n)+contract(part(e,'R',s),YR,n)
def ints(z,name,ndim): v=z[name]; need(v.dtype==np.int64 and v.ndim==ndim and (v.size==0 or max(int(v.max()),-int(v.min()))<2**42),name); return v
def start(z,Q):
  """the operator -Q; Q = 2(K_1 + D_11) after the D4 average"""
  a=int(ints(z,'a',0)); need(abs(a)<=AMAX,'a'); res=np.zeros(len(mons),object)                        # amplitude a/4096
  for d,f in zip(Q,(F(1),F(-2*a,AQ),F(a*a,AQ*AQ))):
    for k,v in d.items(): w=2*f*v*(1<<(2*SH+QB)); need(w.denominator==1,'scale'); res[k]-=int(w)
  return a,res
def vectors(z,name,e): R=ints(z,name,3); need(R.shape[0]<=400 and R.shape[2]==e['n'],name); return R
def finish(res,lam,ST,full):
  """subtract the commutators, reduce by spin rotations and return kappa = -r_1 + sum |r_m| and the second term"""
  one=1<<(2*SH+QB); need(lam.shape==(len(ST),),'lam'); fin={}
  for l,s in zip(lam.tolist(),ST):
    for k,v in s.items(): res[k]-=l*v<<(SH+QB)
  for k in range(len(mons)):
    if res[k]:
      for i,b in full[k].items(): fin[i]=fin.get(i,0)+b*res[k]
  r1=F(fin.pop(ids[(),()],0))/one; tot=sum(abs(v) for v in fin.values())/one; return -r1+F(5,3)*tot,float(tot)
def square(z,name,e,s): R=vectors(z,name,e); need(R.shape[1]==1,'shape'); return contract(part(e,'G',s),gram(R[:,0])*QC,len(mons))
DIRS=((-1,0),(1,0),(0,-1),(0,1))
def cell(fn,BL,ST,Q,full):
  """returns the strip, a, the vertices, the directions, [(T_c, kappa_c)], the largest rest"""
  z=np.load(fn,allow_pickle=False); T1,T2=finite(z,'strip',2); need(0<T1<T2,'strip'); n=len(mons); a,res=start(z,Q)
  V=ints(z,'vertices',2); need(V.shape[1]==2 and 1<=len(V)<=20,'vertices'); V=[(F(x,1000),F(y,1000)) for x,y in V.tolist()]; need(all(abs(x)<50 and abs(y)<50 for x,y in V),'vertices')
  D=ints(z,'unbounded',1).tolist(); need(len(set(D))==len(D) and all(0<=d<4 for d in D),'directions')      # indices into DIRS
  B=ints(z,'eblocks',2); need(B.shape[1]==3 and len(B)<=5000,'blocks'); out=[]; mt=0.; use=[set(),set()]
  for b,x4,s in B.tolist(): need(0<=b<len(BL) and BL[b]['kind']=='eeb' and s in(0,1),'block'); use[s].add(BL[b]['ch'])
  for d in D: v=DIRS[d]; s=0 if v[0] else 1; need(use[s]<={-(v[0]+v[1])},'unbounded direction')               # towards -infinity only ch = +1
  E=[vectors(z,f'E{q}',BL[b]) for q,(b,_,_) in enumerate(B.tolist())]
  for iv,v in enumerate(V):
    for it,T in enumerate((T1,T2)):
      c=2*iv+it; r=res.copy(); S=ints(z,f'blocks{c}',2); need(len(S)<=5000 and (S.shape[1]==2 or not len(S)),'blocks')
      for q,(b,x4,s) in enumerate(B.tolist()): r-=eeb(BL[b],s,E[q],F(x4,4),T,v[s],n)
      for q,(b,s) in enumerate(S.tolist()): need(0<=b<len(BL) and s in((0,1) if BL[b]['two'] else (0,)),'block'); r-=square(z,f'R{c}_{q}',BL[b],s)
      k,tot=finish(r,ints(z,f'lam{c}',1),ST,full); out.append((T,k)); mt=max(mt,tot)
  sym=sorted((b,x4,s,E[q].tobytes()) for q,(b,x4,s) in enumerate(B.tolist()))==sorted((b,x4,1-s,E[q].tobytes()) for q,(b,x4,s) in enumerate(B.tolist()))   # the same for both spins: valid at the mirrored vertices too
  return (T1,T2),a,V,D,out,mt,sym
def folder(DIR):
  ids.clear(); mons.clear(); memo.clear(); canon(((),())); BL,ST,Q=load_ops(DIR); full=spin_reduction(); print(f'{len(BL)} blocks, {len(mons)} moments, {sum(len(v)==1 and v.get(k)==1 for k,v in enumerate(full))} independent, t={time.time()-t0:.0f}s',flush=True); done=[]
  for fn in sorted(glob.glob(os.path.join(DIR,'f_*.npz'))):
    t,a,V,D,k,tot,sym=cell(fn,BL,ST,Q,full); done.append((t,a,V,D,k,sym)); print(ascii(os.path.basename(fn)),'T [%.12g,%.12g]'%t,'vertices',' '.join('(%g,%g)'%v for v in V),'unbounded',[DIRS[d] for d in D],'both spins alike' if sym else '','a = %d/4096'%a,'kappa <= '+' '.join(up(v) for _,v in k),'residual %.1e'%tot,'margin '+down(min(16*T/PI_HI-v for T,v in k),5),'t=%.0fs'%(time.time()-t0),flush=True)
  return done
AMAX=200                                                        # |a| <= 200/4096 = 0.0488, the range of the angular norm bound (angular.py)
BOX=F(100)
def hull(V):
  """convex hull, counterclockwise, exact"""
  V=sorted(set(V)); cr=lambda o,a,b:(a[0]-o[0])*(b[1]-o[1])-(a[1]-o[1])*(b[0]-o[0])
  if len(V)<3: return V
  def half(l):
    h=[]
    for p in l:
      while len(h)>1 and cr(h[-2],h[-1],p)<=0: h.pop()
      h.append(p)
    return h[:-1]
  return half(V)+half(V[::-1])
def region(V,D,sym):
  """the cell cut to the box |mu| <= BOX: hull of the vertices moved to the edge of the box along the unbounded directions.  All vertices lie inside the box (|.| < 50),
  so a cell that reaches an edge of the box is unbounded in that direction, and what is covered in the box is covered outside too"""
  P=list(V)
  for d in D: v=DIRS[d]; P+=[(v[0]*BOX if v[0] else x,v[1]*BOX if v[1] else y) for x,y in P]
  if sym: P+=[(y,x) for x,y in P]
  return hull(P)
def clip(P,a,b,c):
  """part of the convex polygon P with a x + b y <= c"""
  o=[]; f=lambda p:a*p[0]+b*p[1]-c
  for p,q in zip(P,P[1:]+P[:1]):
    u,v=f(p),f(q)
    if u<=0: o.append(p)
    if (u<0<v) or (v<0<u): t=u/(u-v); o.append((p[0]+t*(q[0]-p[0]),p[1]+t*(q[1]-p[1])))
  return o
area=lambda P:abs(sum(p[0]*q[1]-p[1]*q[0] for p,q in zip(P,P[1:]+P[:1]))) if len(P)>2 else 0
def uncovered(cells):
  """convex pieces of positive area of {u >= d, u + d <= 8} in the box outside all cells and their mirror images.  Cells are closed, so a rest of area zero is covered"""
  rest=[hull([(-BOX,-BOX),(BOX,-BOX),(BOX,8-BOX),(F(4),F(4))])]
  for C in cells+[hull([(y,x) for x,y in C]) for C in cells]:
    if len(C)<3: continue
    nw=[]
    for P in rest:
      for p,q in zip(C,C[1:]+C[:1]):                             # inside: left of every edge p -> q
        a,b=q[1]-p[1],p[0]-q[0]; c=a*p[0]+b*p[1]; out=clip(P,-a,-b,-c)
        if area(out)>0: nw.append(out)
        P=clip(P,a,b,c)
        if area(P)==0: break
    rest=nw
  return rest
def verdict(done,norms=None):
  """cover of the (mu_u,mu_d) plane in one strip [T1,T2] with T2 >= 0.319 and with one amplitude"""
  good=[]; cells=[]
  need(done and len({c[0] for c in done})==1 and len({c[1] for c in done})==1,'exactly one strip and one amplitude needed'); (T1,T2),a=done[0][:2]
  for _,_,V,D,k,sym in done:
    if not all(0<v<16*T/PI_HI for T,v in k): print('not closed: vertices',' '.join('(%g,%g)'%v for v in V)); continue
    good+=k; cells.append(region(V,D,sym))
  rest=uncovered(cells)
  for P in rest[:20]: print('not covered:',' '.join('(%g,%g)'%(float(x),float(y)) for x,y in P))
  need(T2>=F(319,1000) and not rest,'NO COMPLETE COVER')
  # rotation with q = lam/8 for T1 <= T <= T2: kappa <= 16 T/(pi lam) gives the exponent 4q - pi kappa q^2/T >= lam/4; angular condition 2 (q^2/4) N/T < 1/pi, strongest at T1
  import angular; nb=angular.bound(abs(a),norms); lam=min(min(16*T/(PI_HI*v) for T,v in good),F(11,10)); al=128*T1/(PI_HI*lam*lam); need(lam>1 and nb<al,'angular part')
  print(f'angular part: N <= {up(nb,3)} for |a| = {abs(a)}/4096, allowed {down(al,3)}')
  print(f'ACCEPTED: 0 < kappa(T,mu) <= 16 T/(pi lambda) for all mu_up, mu_down and {float(T1):.12g} <= T <= {float(T2):.12g}, lambda >= {down(lam)}; decay exponent at least lambda/4 >= {down(lam/4)} there')
  print(f'for T >= 0.319, with a = 0, kappa = 16/pi^2 and q = 0.319 pi/8 (operator inequality, see the text): at least 0.319 pi/4 >= {down(F(319,4000)*PI_LO)}'); return lam
if __name__=='__main__':
  main(lambda:verdict([c for d in sys.argv[1:] for c in folder(d)]))
