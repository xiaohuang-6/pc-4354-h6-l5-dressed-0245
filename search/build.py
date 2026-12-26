import subprocess,itertools,numpy as np,scipy.sparse as sp,time,sys,os
from fractions import Fraction as F
D=os.path.dirname(os.path.abspath(__file__))
G=[(1,0,0,1),(-1,0,0,1),(1,0,0,-1),(-1,0,0,-1),(0,1,1,0),(0,-1,1,0),(0,1,-1,0),(0,-1,-1,0)]
GS=[int(v) for v in os.environ.get('GS','0,1,2,3,4,5,6,7').split(',')]; G=[G[i] for i in GS]
g_=lambda g,p:(G[g][0]*p[0]+G[g][1]*p[1],G[g][2]*p[0]+G[g][3]*p[1])
IR={'A1':[(g,1) for g in range(8)],'A2':[(g,1 if g in(0,3,5,6) else -1) for g in range(8)],'B1':[(g,1 if g in(0,1,2,3) else -1) for g in range(8)],
    'B2':[(g,1 if g in(0,3,4,7) else -1) for g in range(8)],'E':[(0,1),(1,-1),(2,1),(3,-1)]}
NG=len(GS)
if NG==4: IR={'pp':[(0,1),(1,1),(2,1),(3,1)],'pm':[(0,1),(1,1),(2,-1),(3,-1)],'mp':[(0,1),(1,-1),(2,1),(3,-1)],'mm':[(0,1),(1,-1),(2,-1),(3,1)]}   # GS = 1, g, h, gh
if NG==2: IR={'p':[(0,1),(1,1)],'m':[(0,1),(1,-1)]}
key=lambda o:(o[0],o[2],o[3],o[1])
def canonp(p): # polynomial: list (coef,[ops]) with creations left of annihilations -> sorted dict
  d={}
  for c,m in p:
    m=list(m); s=1
    for i in range(1,len(m)):
      j=i
      while j>0 and key(m[j])<key(m[j-1]): m[j],m[j-1]=m[j-1],m[j]; s=-s; j-=1
    if any(key(m[i])==key(m[i-1]) for i in range(1,len(m))): continue
    d[tuple(m)]=d.get(tuple(m),0)+c*s
  return {k:v for k,v in d.items() if v}
def actp(g,p): return [(c,[(o[0],o[1],*g_(g,o[2:])) for o in m]) for c,m in p]
conj=lambda p:[(c,[(1-o[0],o[1],o[2],o[3]) for o in m[::-1]]) for c,m in p]
C=lambda s,x:(0,s,*x)
A=lambda s,x:(1,s,*x)
# --- operator families (highest- or lowest-weight members of spin multiplets), normal ordered
def c1(z): return [(1,[A(0,z)])]
def Ec(x,y,z): return [(1,[C(s,x),A(s,y),A(0,z)]) for s in(0,1)]
def quart(x,y,z): return [(1,[C(1,x),A(0,y),A(0,z)])]
def one(): return [(1,[])]
def E1(x,y): return [(1,[C(s,x),A(s,y)]) for s in(0,1)]
def EE(x,y,z,w): return [(1,[C(s,x),C(r,z),A(r,w),A(s,y)]) for s in(0,1) for r in(0,1)]
def T1(x,y): return [(1,[C(0,x),A(1,y)])]
def TE(x,y,z,w): return [(1,[C(0,x),C(r,z),A(r,w),A(1,y)]) for r in(0,1)]
def D0(x,y): return [(1,[A(0,x),A(1,y)]),(1,[A(0,y),A(1,x)])]
def D1(x,y): return [(1,[A(0,x),A(0,y)])]
def ED0(z,w,x,y): return [(c,[C(r,z),A(r,w)]+m) for r in(0,1) for c,m in D0(x,y)]
def ED1(z,w,x,y): return [(c,[C(r,z),A(r,w)]+m) for r in(0,1) for c,m in D1(x,y)]
def EEc(a,b,x,y,z): return [(1,[C(r,a),C(s,x),A(s,y),A(r,b),A(0,z)]) for s in(0,1) for r in(0,1)]
def ccc(x,y,z): return [(1,[A(0,x),A(1,y),A(0,z)]),(-1,[A(1,x),A(0,y),A(0,z)])]
def indep(ps):
  """drop zero and linearly dependent polynomials (exact elimination over the rationals)"""
  out=[];piv={}
  for p in ps:
    d=canonp(p)
    if not d: continue
    r={k:F(v) for k,v in d.items()}
    while r:
      k=min(r); 
      if k not in piv: break
      q=piv[k]; f=r[k]
      for a,b in q.items():
        t=r.get(a,F(0))-f*b
        if t: r[a]=t
        else: r.pop(a,None)
    if r: k=min(r); f=r[k]; piv[k]={a:b/f for a,b in r.items()}; out.append(p)
  return out
def orbits(ps,ir):
  """symmetrised combinations: representatives a with sum_g chi(g) g a != 0, linearly independent"""
  H=IR[ir]; seen={}; reps=[]; rows=[]
  for p in ps:
    k=frozenset(canonp(p).items()); 
    if k in seen: continue
    s=[]
    for g,ch in H:
      q=actp(g,p); d=canonp(q); seen[frozenset(d.items())]=1; seen[frozenset((a,-b) for a,b in d.items())]=1; s+=[(ch*c,m) for c,m in q]
    if canonp(s): reps.append(p); rows.append(s)
  keep=indep(rows); ks={id(r) for r in keep}; return [p for p,r in zip(reps,rows) if id(r) in ks]
def make(sectors,tag,irr=tuple(IR),verbose=True,aux=None,comm=None):
  """sectors: {name: [polynomials]}.  Returns dict with blocks and the linear map to independent moments"""
  bl=[]
  for nm,ps in sectors.items():
    ps=indep(ps)
    for ir in irr:
      r=orbits(ps,ir)
      if r: bl.append((nm,ir,r))
  bl=[(nm,ir,r,0) for nm,ir,r in bl]
  for nm,ps in (aux or {}).items():
    ps=indep(ps)
    for ir in irr:
      r=orbits(ps,ir)
      if r: bl+=[(nm+t,ir,r,k) for t,k in ((':G',0),(':C',1),(':R',2))]
  t0=time.time(); txt=[str(len(bl))]
  for nm,ir,r,ty in bl:
    H=IR[ir]; txt.append(f'{ty} '+f'{len(H)} '+' '.join(f'{g} {c}' for g,c in H)+f' {len(r)}')
    for p in (r if ty!=1 else r+[comm(p) for p in r]): txt.append(f'{len(p)} '+' '.join(f'{c} {len(m)} '+' '.join('%d %d %d %d'%o for o in m) for c,m in p))
  open(f'{D}/{tag}.in','w').write('\n'.join(txt)+'\n')
  r=subprocess.run([f'{D}/gen',f'{tag}.bin',f'{tag}.rel',f'{tag}.mon'],stdin=open(f'{D}/{tag}.in'),capture_output=True,text=True,cwd=D)
  if r.returncode: raise SystemExit(r.stderr)
  if verbose: print(r.stderr.strip().split('\n')[-1],f'{time.time()-t0:.0f}s',flush=True)
  trip=None
  mons=[]
  for l in open(f'{D}/{tag}.mon'):
    v=list(map(int,l.split())); mons.append(tuple(tuple(v[1+4*i:5+4*i]) for i in range(v[0])))
  rel=[]
  for l in open(f'{D}/{tag}.rel'):
    v=list(map(int,l.split())); rel.append({v[1+2*i]:v[2+2*i] for i in range(v[0])})
  # exact elimination of dependent moments (highest index eliminated first)
  piv={}
  def reduce(r):
    r={k:F(v) for k,v in r.items()}; out={}
    while r:
      k=max(r); f=r.pop(k)
      if k in piv:
        for a,b in piv[k].items():
          t=r.get(a,F(0))+f*b
          if t: r[a]=t
          else: r.pop(a,None)
      else: out[k]=f
    return out
  for x in rel:
    r=reduce(x)
    if r: k=max(r); f=r.pop(k); piv[k]={a:-b/f for a,b in r.items()}
  full={}
  for k in range(len(mons)): full[k]=reduce({k:1})
  free=[k for k in range(len(mons)) if k not in piv]
  if verbose: print('monomials',len(mons),'independent moments',len(free),'blocks',[(q[0],q[1],len(q[2])) for q in bl],f'{time.time()-t0:.0f}s',flush=True)
  return dict(blocks=[q[:3] for q in bl],types=[q[3] for q in bl],trip=trip,mons=mons,full=full,free=free,tag=tag)
def mid(P,m):  # id of a monomial already in canonical form somewhere
  if not hasattr(mid,'c') or mid.c[0] is not P: mid.c=(P,{k:i for i,k in enumerate(P['mons'])})
  best=None
  for hc in(0,1):
    for g in range(NG):
      for f in(0,1):
        q=[(o[0]^hc,o[1]^f,*g_(g,o[2:])) for o in (m[::-1] if hc else m)]
        if q: a=min(o[2] for o in q); b=min(o[3] for o in q); q=[(o[0],o[1],o[2]-a,o[3]-b) for o in q]
        s=1
        for i in range(1,len(q)):
          j=i
          while j>0 and key(q[j])<key(q[j-1]): q[j],q[j-1]=q[j-1],q[j]; s=-s; j-=1
        if tuple(q) in mid.c[1]: return mid.c[1][tuple(q)],s
  return None
