"""pmodel.py: moments for states with rotations about the z axis only, spin 0 and 1 parts, in variables even and odd under spin flip.
The blocks for spin down are images of those for spin up, so only the latter are generated."""
import os
os.environ.pop('NOREL',None)
from corner import *
import subprocess,build
os.environ.pop('NOREL',None)                                  # hrun sets it; here the relations for spin >= 2 are used
def canon_py(m):
  best=None;bs=0
  for hc in (0,1):
    q0=[(o[0]^hc,o[1],o[2],o[3]) for o in (m[::-1] if hc else m)]
    for g in range(8):
      a,b,c,d=build.G[g]; q=[(o[0],o[1],a*o[2]+b*o[3],c*o[2]+d*o[3]) for o in q0]; x0=min(o[2] for o in q); y0=min(o[3] for o in q); q=[((o[0],o[2]-x0,o[3]-y0,o[1])) for o in q]; s=1
      for i in range(1,len(q)):
        j=i
        while j>0 and q[j]<q[j-1]: q[j],q[j-1]=q[j-1],q[j]; s=-s; j-=1
      if best is None or q<best: best,bs=q,s
  return tuple((o[0],o[3],o[1],o[2]) for o in best),bs
def generate(sectors,aux,tag,comm):
  bl=[]
  for nm,ps in sectors.items():
    ps=indep(ps)
    for ir in IR:
      r=orbits(ps,ir)
      if r: bl.append((nm,ir,r,0))
  for nm,ps in aux.items():
    ps=indep(ps)
    for ir in IR:
      r=orbits(ps,ir)
      if r: bl+=[(nm+t,ir,r,k) for t,k in ((':G',0),(':C',1),(':R',2))]
  txt=[str(len(bl))]
  for nm,ir,r,ty in bl:
    H=IR[ir]; txt.append(f'{ty} '+f'{len(H)} '+' '.join(f'{g} {c}' for g,c in H)+f' {len(r)}')
    for p in (r if ty!=1 else r+[comm(p) for p in r]): txt.append(f'{len(p)} '+' '.join(f'{c} {len(m)} '+' '.join('%d %d %d %d'%o for o in m) for c,m in p))
  open(f'{D}/{tag}.in','w').write('\n'.join(txt)+'\n'); r=subprocess.run([f'{D}/gen2',f'{tag}.bin',f'{tag}.rel',f'{tag}.mon'],stdin=open(f'{D}/{tag}.in'),capture_output=True,text=True,cwd=D)
  if r.returncode: raise SystemExit(r.stderr)
  mons=[]
  for l in open(f'{D}/{tag}.mon'): v=list(map(int,l.split())); mons.append(tuple(tuple(v[1+4*i:5+4*i]) for i in range(v[0])))
  rel=[]
  for l in open(f'{D}/{tag}.rel'): v=list(map(int,l.split())); rel.append({v[1+2*i]:v[2+2*i] for i in range(v[0])})
  return bl,mons,rel
def eliminate(rels):
  piv={}
  def reduce(r):
    r={k:F(v) for k,v in r.items() if v}; out={}
    while r:
      k=max(r); f=r.pop(k)
      if k in piv:
        for a,b in piv[k].items():
          t=r.get(a,F(0))+f*b
          if t: r[a]=t
          else: r.pop(a,None)
      else: out[k]=f
    return out
  seen=set()
  for x in rels:
    x={k:v for k,v in x.items() if v}
    if not x: continue
    q=tuple(sorted(x.items()))
    if q in seen: continue
    seen.add(q); r=reduce(x)
    if r: k=max(r); f=r.pop(k); piv[k]={a:-b/f for a,b in r.items()}
  return reduce,piv
class PModel(Model):
  def __init__(M,cf,al):
    t0=time.time(); tag=cf['tag']+'_p%d'%os.getpid(); os.environ['X5']=repr(cf.get('X5',[])); os.environ['L5']=repr(cf.get('L5',[])); st=cf['st']
    SEC=comp({**SETS[st[0]],**eval(st[1:] or '{}')}); AUX=charged(*eval(cf['CH'])); more5(SEC,AUX); M.SEC=SEC; bl,mons,rel=generate(SEC,AUX,tag,commp); print('blocks',max(len(b[2]) for b in bl),'monomials',len(mons),'relations',len(rel),'t %.0f'%(time.time()-t0),flush=True)
    ix={m:i for i,m in enumerate(mons)}; J=[];S=[]; i=0
    while i<len(mons):
      m=mons[i]
      if not m: J.append(i);S.append(1); i+=1; continue
      c,s=canon_py([(o[0],1-o[1],o[2],o[3]) for o in m])
      if c not in ix: ix[c]=len(mons); mons.append(c)
      J.append(ix[c]);S.append(s); i+=1
    J=np.array(J);S=np.array(S); n=M.nm=len(mons); assert (J[J]==np.arange(n)).all(); print('with spin flip',n,'t %.0f'%(time.time()-t0),flush=True)
    P=M.P=dict(mons=mons,blocks=[b[:3] for b in bl]); rep=np.minimum(np.arange(n),J)
    def par(i):                                                # monomial i = c_e e_rep + c_o o_rep
      if J[i]==i: return (1,0) if S[i]>0 else (0,1)
      return (1,1) if rep[i]==i else (int(S[i]),-int(S[i]))
    PR=[par(i) for i in range(n)]
    def split(r):
      e={};o={}
      for k,v in r.items():
        a,b=PR[k]; q=int(rep[k])
        if a: e[q]=e.get(q,0)+a*v
        if b: o[q]=o.get(q,0)+b*v
      return {k:v for k,v in e.items() if v},{k:v for k,v in o.items() if v}
    sp_=[split(r) for r in rel]; re_,pe=eliminate([a for a,_ in sp_]); ro_,po=eliminate([b for _,b in sp_]); del sp_
    reps=np.unique(rep); fe=[int(k) for k in reps if PR[k][0] and k not in pe]; fo=[int(k) for k in reps if PR[k][1] and k not in po]; assert mons[0]==() and fe[0]==0; M.fe=fe[1:]; M.fo=fo
    ve={k:i for i,k in enumerate(M.fe)}; vo={k:len(ve)+i for i,k in enumerate(fo)}; M.var={**{('e',k):i for k,i in ve.items()},**{('o',k):i for k,i in vo.items()}}; M.ne=len(ve); R_=[];C_=[];V_=[]; const=M.const=np.zeros(n)
    Fe={int(k):re_({int(k):1}) for k in reps if PR[k][0]}; Fo={int(k):ro_({int(k):1}) for k in reps if PR[k][1]}
    for k in range(n):
      a,b=PR[k]; q=int(rep[k])
      if a:
        for c,v in Fe[q].items():
          if c==0: const[k]+=a*float(v)
          else: R_.append(k);C_.append(ve[c]);V_.append(a*float(v))
      if b:
        for c,v in Fo[q].items(): R_.append(k);C_.append(vo[c]);V_.append(b*float(v))
    Ex=M.Ex=sp.csr_matrix((V_,(R_,C_)),shape=(n,len(M.var))); print('variables even',len(ve),'odd',len(vo),'t %.0f'%(time.time()-t0),flush=True); Pm=sp.csr_matrix((S.astype(float),(np.arange(n),J)),shape=(n,n))
    tr=np.fromfile(f"{D}/{tag}.bin",dtype=np.int32).reshape(-1,5); stt=np.searchsorted(tr[:,0],np.arange(len(bl)+1)); H=M.H={}; M.SOS=[]; M.sosname=[]
    for b,(nm,ir,rp,ty) in enumerate(bl):
      t=tr[stt[b]:stt[b+1]]; m=len(rp); X=fullm(sp.csr_matrix((t[:,4].astype(float),(t[:,1].astype(np.int64)*m+t[:,2],t[:,3])),shape=(m*m,n)),m)
      if ':' in nm:
        base,q=nm.split(':')
        for sfx,Y in (('|u',X),('|d',X@Pm)): H.setdefault((base+sfx,ir),{})[q]=Y; H[base+sfx,ir]['m']=m
      elif nm in SPIN0: M.SOS.append(M.scaled(nm,ir,m,X)); M.sosname.append((nm,ir))
      else:
        Y=X@Pm; a,b_=(1.25,.25) if nm in('n1','p1','q1') else (1.,0.)
        for sfx,Z in (('|u',a*X+b_*Y),('|d',a*Y+b_*X)): M.SOS.append(M.scaled(nm+sfx,ir,m,Z)); M.sosname.append((nm+sfx,ir))
    del tr
    for x in ('in','bin','rel','mon'):
      if os.path.exists(f'{D}/{tag}.{x}'): os.remove(f'{D}/{tag}.{x}')
    M.keys=sorted(H); rl=relations(P,4); rows=[];bb=[]; M.rowmap=[]
    for kr,r in enumerate(rl):
      v=np.zeros(len(M.var)); k0=0.; seen=0
      row=sum(w*Ex[k] for k,w in r.items()); k0=sum(w*const[k] for k,w in r.items()); e=row[:,:M.ne]; o=row[:,M.ne:]
      if abs(e).sum()>1e-9: M.rowmap.append((kr,0)); rows.append(sp.hstack([e,sp.csr_matrix((1,o.shape[1]))]));bb.append(-k0)
      if abs(o).sum()>1e-9: M.rowmap.append((kr,1)); rows.append(sp.hstack([sp.csr_matrix((1,e.shape[1])),o]));bb.append(0.)
    Bm=sp.vstack(rows).tocsr(); G=(Bm@Bm.T).toarray(); w,U_=np.linalg.eigh(G); k=w>1e-9*w[-1]; Bq=np.asarray((Bm.T@U_[:,k]).T)/np.sqrt(w[k])[:,None]; Bq[abs(Bq)<1e-12]=0; M.B=sp.csr_matrix(Bq); M.b=(U_[:,k].T@np.array(bb))/np.sqrt(w[k]); M.lamT=U_[:,k]/np.sqrt(w[k])
    tb=table(1,False); f=lambda s:(C(s,(0,0)),A(s,(1,0))); M.hop=M.lin({f(0):2.,f(1):2.}); M.L=M.lin(tb['Lxx'][0]); M.M2=M.lin(tb['Mxx'][0,0]); M.nu,M.nd=[M.lin({(C(s,(0,0)),A(s,(0,0))):1.}) for s in (0,1)]; M.D=M.lin({((0,0,0,0),(0,1,0,0),(1,0,0,0),(1,1,0,0)):-1.})
    ob=[(M.hop,2.),(M.L,4*al),(M.M2,2*al*al)]; M.cQ=-sum(f*v[0] for v,f in ob); M.cQ0=-sum(f*v[1] for v,f in ob); print('model t %.0f relations %d nnz squares %.1fM'%(time.time()-t0,int(k.sum()),sum(b[3].nnz for b in M.SOS)/1e6),flush=True)
if __name__=='__main__':                                      # test on the small set against corner.py
  cf=json.load(open(sys.argv[1])); t0=time.time(); M=PModel(cf,int(sys.argv[2])/4096); import resource; print('peak MB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024)
  if len(sys.argv)>3:
    T,mu,h=map(float,sys.argv[3].split(',')); solve_point(M,cf,T,mu,h,int(sys.argv[4]),int(sys.argv[5]))
