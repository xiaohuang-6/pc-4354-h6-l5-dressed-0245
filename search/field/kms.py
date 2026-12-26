# floating-point test: sup of K_x+K_y per site over states with D4 and spin symmetry that satisfy moment positivity, stationarity and
# the energy-entropy inequality on a finite set of local operators; density fixed
import math
from t4 import *
from t5 import *
def commp(p,U=8,mu=0):
  """[H - mu N, p] for a polynomial of normal ordered monomials"""
  d={}
  for c,m in p:
    m2={}; norder(tuple(m),1,m2)
    for q,v in m2.items():
      for a,b in commH(q,U).items(): d[a]=d.get(a,0)+c*v*b
  return [(v,list(k)) for k,v in d.items() if v] or [(0,[])]
def assembleK(P,n,T,mu,xs,U=8.,obj='K',Emax=None):
  full,free=P['full'],P['free']; i1=mid(P,())[0]; ro=mid(P,((0,0,0,0),(1,0,0,0)))[0]; fixed={i1:1.,ro:n/2} if n else {i1:1.}
  var={k:i for i,k in enumerate([k for k in free if k not in fixed])}; nz=len(var); R=[];Cc=[];V=[];const=np.zeros(len(P['mons']))
  for k,e in full.items():
    for a,b in e.items():
      if a in fixed: const[k]+=float(b)*fixed[a]
      else: R.append(k);Cc.append(var[a]);V.append(float(b))
  Ex=sp.csr_matrix((V,(R,Cc)),shape=(len(P['mons']),nz)); tr=np.fromfile(f"{D}/{P['tag']}.bin",dtype=np.int32).reshape(-1,5); st=np.searchsorted(tr[:,0],np.arange(len(P['blocks'])+1)); blocks=[]; hold={}
  for b,((nm,ir,r),ty) in enumerate(zip(P['blocks'],P['types'])):
    t=tr[st[b]:st[b+1]]; m=len(r); idx=t[:,1].astype(np.int64)*m+t[:,2]; Mm=sp.csr_matrix((t[:,4].astype(float),(idx,t[:,3])),shape=(m*m,len(P['mons'])))
    if ':' in nm:
      base,q=nm.split(':'); hold[(base,ir,q)]=Mm
      if q!='R': continue
      ch=1 if base.startswith('a') else -1 if base.startswith('c') else 0   # [ -mu N, a ] = +mu a for one annihilated particle
      for x in xs:
        T1,T2=CELL[:2] if CELL else (T,T); m1,m2=CELL[2:] if CELL else (mu,mu)
        if ch<0 and m1<-90: continue
        aG=math.ceil(QQ*((m2 if ch>0 else -m1 if ch<0 else 0.)-(T1 if 1+x-1e-9>=0 else T2)*(1+x-1e-9))); aR=math.ceil(QQ*T2*math.exp(x)); fac=1/(1+math.exp(x)+abs(x))/T2
        E=(hold[(base,ir,'C')]/2+aG/QQ*hold[(base,ir,'G')]+aR/QQ*hold[(base,ir,'R')])*fac; blocks.append(('eeb',ir,m,E)); EEB.append((base,ir,x,aG,aR,fac))
    else: blocks.append((nm,ir,m,Mm))
  out=[]
  for nm,ir,m,Mm in blocks:
    dg=np.array(abs(Mm[np.arange(m)*(m+1)]).sum(1)).ravel(); s=1/np.sqrt(np.maximum(dg,1e-9)); sc=np.outer(s,s).ravel(); out.append([nm,ir,m,(sp.diags(sc)@(Mm@Ex)).tocsr(),(Mm@const)*sc,s])
  hx=mid(P,((0,0,0,0),(1,0,1,0))); hy=mid(P,((0,0,0,0),(1,0,0,1))); do=mid(P,((0,0,0,0),(0,1,0,0),(1,0,0,0),(1,1,0,0))); vec=[];cs=[]
  c2=math.cos(math.radians(TH))**2
  for (k,sg),w in((hx,-4.),(hy,-4.),(do,-1.)): e=Ex[k]; vec.append(w*sg*np.asarray(e.todense()).ravel()); cs.append(w*sg*const[k])
  Kth=(2*(c2*vec[0]+(1-c2)*vec[1]),2*(c2*cs[0]+(1-c2)*cs[1])); vec=[vec[0]+vec[1],vec[2]]; cs=[cs[0]+cs[1],cs[2]]
  if Emax is not None: out.append(['E','A1',1,sp.csr_matrix(-(vec[0]+U*vec[1])[None,:]),np.array([Emax-cs[0]-U*cs[1]]),np.ones(1)])
  if obj=='E': return out,vec[0]+U*vec[1],cs[0]+U*cs[1],var,vec,cs
  return out,Kth[0],Kth[1],var,vec,cs
def clean(B,b,bl):
  """remove moments that occur in no block from the relations, then keep independent rows"""
  if B.shape[1]>2500:
    B=B.toarray(); u,s,vt=np.linalg.svd(B,full_matrices=False); r=int((s>1e-8*s.max()).sum()); return sp.csr_matrix(np.where(abs(vt[:r])<1e-12,0,vt[:r])),(u[:,:r].T@b)/s[:r]
  A=sp.vstack([x[3] for x in bl]).tocsr(); N=(A.T@A).toarray(); e,V=np.linalg.eigh(N); V0=V[:,e<1e-9*e[-1]]; print('undetermined combinations',V0.shape[1],'next',e[V0.shape[1]]/e[-1])
  use=np.zeros(B.shape[1],bool); B=B.toarray(); Bf=B@V0
  if V0.shape[1]: u,s,_=np.linalg.svd(Bf,full_matrices=True); r=int((s>1e-9*max(1,s.max(initial=0))).sum()); U=u[:,r:]; B=U.T@B; b=U.T@b
  u,s,vt=np.linalg.svd(B,full_matrices=False); r=int((s>1e-8*s.max(initial=1)).sum()); B=(u[:,:r].T@B)/s[:r,None]; b=(u[:,:r].T@b)/s[:r]; B[abs(B)<1e-12]=0
  print('relations kept',r,'of',len(s)); return sp.csr_matrix(B),b
QQ=1<<24
SETS={'S':{'Ec':[(1,3)]},'M':{'Ec':[(0,4),(1,3),(2,2)]},'L':{'Ec':[(0,5),(1,4),(2,3)]}}
def neutral(Rm,sm): # E1, T1 with spread<=sm inside ball Rm
  p=shifted(2,sm,Rm); return {'n0e':[E1(*t) for t in p],'n1e':[T1(*t) for t in p]}
def charged(Rc,e3=None):
  a=[c1(z) for z in ball(Rc)]+([Ec(*t) for s,r in e3 for t in shifted(3,s,r)] if e3 else []); return {'a1/2e':a,'c1/2e':[conj(p) for p in a]}
def words(kind,sites,kmax):
  """normal ordered words on the given sites. kind 'n0' (spin 0, neutral), 'n1' (spin 1 lowering), 'a' (spin 1/2, one annihilated), k spin-0 pairs"""
  out=[]
  for k in range(0 if kind!='n0' else 1,kmax+1):
    for t in itertools.combinations_with_replacement([(x,y) for x in sites for y in sites],k):
      for hd in ([()] if kind=='n0' else [(x,y) for x in sites for y in sites] if kind=='n1' else [(z,) for z in sites]):
        p=[]
        for sp_ in itertools.product((0,1),repeat=k):
          cr=[C(s,x) for s,(x,y) in zip(sp_,t)]; an=[A(s,y) for s,(x,y) in zip(sp_,t)][::-1]
          if kind=='n1': cr=[C(0,hd[0])]+cr; an=an+[A(1,hd[1])]
          if kind=='a': an=an+[A(0,hd[0])]
          m=cr+an
          if len(set(m))==len(m): p.append((1,m))
        if p: out.append(p)
  return indep(out)
def cluster_ops(spec):
  """spec: dict kind -> list of (sites,kmax)"""
  r={}
  for kd,l in spec.items():
    ps=indep([p for sites,k in l for p in words(kd,sites,k)])
    if kd=='a': r['a1/2b']=ps; r['c1/2b']=[conj(p) for p in ps]
    else: r[kd+'b']=ps
  return r
TH=45.
O_=(0,0);X_=(1,0); CELL=None; EEB=[]
if __name__=='__main__':
  import argparse; q=argparse.ArgumentParser(); q.add_argument('--set',default='S'); q.add_argument('--n',default='0.75'); q.add_argument('--T',default='.25'); q.add_argument('--mu',default='1'); q.add_argument('--neutral',default=''); q.add_argument('--charged',default=''); q.add_argument('--cl',default=''); q.add_argument('--it',type=int,default=600)
  q.add_argument('--obj',default='K'); q.add_argument('--Emax',type=float); q.add_argument('--xs',default='-6,-4,-3,-2,-1,0,1,2,3,4,6'); q.add_argument('--nostat',action='store_true'); q.add_argument('--tag',default='k'); q.add_argument('--th',type=float,default=45.); q.add_argument('--cell',default=''); q.add_argument('--tol',type=float,default=1e-6); a=q.parse_args(); TH=a.th
  aux={}
  if a.neutral: aux.update(neutral(*eval(a.neutral)))
  if a.charged: aux.update(charged(*eval(a.charged)))
  if a.cl: aux.update(cluster_ops(eval(a.cl)))
  P=make(comp(SETS[a.set]) if a.set!='0' else fam(4,0,3),a.tag,verbose=False,aux=aux,comm=commp); print('blocks',[(x[0],x[1],len(x[2])) for x in P['blocks'] if x[1] in('A1','E')],'moments',len(P['free']),flush=True)
  rel=[] if a.nostat else relations(P,4); xs=[float(v) for v in a.xs.split(',')]
  jobs=[(float(v),float(m),float(t),None) for t in str(a.T).split(',') for m in str(a.mu).split(',') for v in a.n.split(',')] if not a.cell else [(0.,0.,0.,tuple(map(float,c.split(',')))) for c in a.cell.split(';')]
  X0=None; bl0=None
  for n,mu_,T_,ce in jobs:
    a.T=T_; a.mu=mu_; CELL=ce; EEB.clear()
    bl,c,c0,var,vec,cs=assembleK(P,n,a.T,a.mu,xs,obj=a.obj,Emax=a.Emax); kw={}
    if rel: Bm,Bb=assembleB(P,rel,var,n=n); Bm0,Bb0=Bm,Bb; Bm,Bb=clean(Bm,Bb,bl); kw=dict(B=Bm,Bb=Bb)
    r=admm(bl,c,c0,iters=a.it,verbose=max(100,a.it//4),relax=1.7,tol=a.tol,**kw); K=-(vec[0]@r['z']+cs[0]); Do=vec[1]@r['z']+cs[1]; roi=mid(P,((0,0,0,0),(1,0,0,0)))[0]; n=n or 2*r['z'][var[roi]]
    print('RESULT cell',CELL,'set',a.set,'T',a.T,'mu',a.mu,'charged',a.charged,'n %.4f | kappa primal %.4f dual %.4f bound %.4f'%(n,-r['primal'],-r['dual'],-r['lb']),'D %.4f'%Do,'it',r['it'],'t %.0f'%r['t'],flush=True)
