"""hrun.py: relaxation with mu_up = mu+h, mu_down = mu-h (no spin rotation symmetry; moments of spin 0 and 1).  Floating point.
usage: hrun.py CONF OUT a4096 "T,mu,h;..." rounds iters        blocks: every operator for spin up and spin down; triplets only in the combinations free of spin 2"""
import sys,os,json,pickle,math,time
from dr import *
from dr3 import more5
from solve2 import Prob
import kms
SH=34; QC=1<<24; ETA=1e-9; up=lambda v:math.ceil(v*QC)/QC
flip=lambda p:[(c,[(o[0],1-o[1],o[2],o[3]) for o in m]) for c,m in p]
SPIN0=('n0','p0','q0')
os.environ['NOREL']='1'
def T1ops(spec):
  """spin raising operators c+_x,up c_y,down: on sites of a box or ball (spin density) and on bonds inside (spin current)"""
  kind,r,rc=spec; s=[(x,y) for x in range(-3,4) for y in range(-3,4) if (max(abs(x),abs(y))<=r if kind=='box' else abs(x)+abs(y)<=r)]; out=[T1(x,x) for x in s]
  cs=[x for x in s if abs(x[0])+abs(x[1])<=rc]; return out+[T1(x,(x[0]+d[0],x[1]+d[1])) for x in cs for d in ((1,0),(-1,0),(0,1),(0,-1)) if (x[0]+d[0],x[1]+d[1]) in cs]
def spinsets(SEC,AUX,cf={}):
  S={};A={}
  if cf.get('T1S'): t=T1ops(cf['T1S']); AUX=dict(AUX); AUX['t1e']=t; SEC=dict(SEC); SEC['n1']=SEC['n1']+t
  for k,v in SEC.items():
    if k=='n0': S[k]=[one()]+[[t] for p in v[1:] for t in p]                   # c+_x,s c_y,s for each spin
    elif k in('p0','q0'): S[k]=[[t] for p in v for t in p]
    else: S[k+'|u']=v; S[k+'|d']=[flip(p) for p in v]
  for k,v in AUX.items(): A[k+'|u']=v; A[k+'|d']=[flip(p) for p in v]
  return S,A
def cblock(H_,m,T,mu,Z,x0):
  G,Cc,R=[H_[q] for q in 'GCR']; one=np.eye(m); w0=WN[0]; c=x0-ETA+w0; ex=math.exp(x0); O=Cc*.5+up(mu-T*c)*G+up(T*w0*ex)*R
  for s,w,z in zip(SN[1:],WN[1:],Z):
    z=np.where(abs(z)<1e-10,0,z); y=one-z; k=lambda a:sp.csr_matrix(np.kron(a.T,a.T)); zz=k(z); O=O+up(T*w/s)*(k(y)@G)+up(-T*w)*(zz@G)+up(T*w*ex)*(zz@R)
  return O
sg=lambda base:1 if base[0]=='a' else -1
spin=lambda base:1 if base.endswith('|u') else -1
class Model:
  def __init__(M,cf,al):
    tag=cf['tag']+'_%d'%os.getpid(); os.environ['X5']=repr(cf.get('X5',[])); os.environ['L5']=repr(cf.get('L5',[])); st=cf['st']; t0=time.time()
    SEC=comp({**SETS[st[0]],**eval(st[1:] or '{}')}); AUX=charged(*eval(cf['CH'])); more5(SEC,AUX); SEC,AUX=spinsets(SEC,AUX,cf); P=M.P=make(SEC,tag,verbose=False,aux=AUX,comm=commp); rel=relations(P,4)
    print('blocks',max(len(b[2]) for b in P['blocks']),'moments',len(P['mons']),'free',len(P['free']),'t %.0f'%(time.time()-t0),flush=True)
    tr=np.fromfile(f"{D}/{tag}.bin",dtype=np.int32).reshape(-1,5); stt=np.searchsorted(tr[:,0],np.arange(len(P['blocks'])+1)); nm_=len(P['mons']); H=M.H={}; S={}
    for b,(nm,ir,rp) in enumerate(P['blocks']):
      t=tr[stt[b]:stt[b+1]]; m=len(rp); X=fullm(sp.csr_matrix((t[:,4].astype(float),(t[:,1].astype(np.int64)*m+t[:,2],t[:,3])),shape=(m*m,nm_)),m)
      if ':' in nm: base,q=nm.split(':'); H.setdefault((base,ir),{})[q]=X; H[base,ir]['m']=m
      else: S[nm,ir]=(m,X)
    for x in ('in','bin','rel','mon'):
      if os.path.exists(f'{D}/{tag}.{x}'): os.remove(f'{D}/{tag}.{x}')
    i1=mid(P,())[0]; var=M.var={k:i for i,k in enumerate([k for k in P['free'] if k!=i1])}; R_=[];C_=[];V_=[]; const=M.const=np.zeros(nm_)
    for k,e in P['full'].items():
      for a,b in e.items():
        if a==i1: const[k]+=float(b)
        else: R_.append(k);C_.append(var[a]);V_.append(float(b))
    Ex=M.Ex=sp.csr_matrix((V_,(R_,C_)),shape=(nm_,len(var))); M.SOS=[]
    for (nm,ir),(m,X) in S.items():
      M.SOS.append(M.scaled(nm,ir,m,X))
    M.keys=sorted(H); Bm,Bb=assembleB(P,rel,var,n=0); u,s,vt=np.linalg.svd(Bm.toarray(),full_matrices=False); r=int((s>1e-8*s.max()).sum()); M.B=sp.csr_matrix(np.where(abs(vt[:r])<1e-12,0,vt[:r])); M.b=(u[:,:r].T@Bb)/s[:r]
    tb=table(1,False); f=lambda s:(C(s,(0,0)),A(s,(1,0))); M.hop=M.lin({f(0):2.,f(1):2.}); M.L=M.lin(tb['Lxx'][0]); M.M2=M.lin(tb['Mxx'][0,0]); M.nu,M.nd=[M.lin({(C(s,(0,0)),A(s,(0,0))):1.}) for s in (0,1)]; M.D=M.lin({((0,0,0,0),(0,1,0,0),(1,0,0,0),(1,1,0,0)):-1.})
    ob=[(M.hop,2.),(M.L,4*al),(M.M2,2*al*al)]; M.cQ=-sum(f*v[0] for v,f in ob); M.cQ0=-sum(f*v[1] for v,f in ob); print('model t %.0f relations %d'%(time.time()-t0,r),flush=True)
  def lin(M,d):
    v=np.zeros(M.Ex.shape[1]); k0=0.
    for k,w in d.items():
      if not k: k0+=w; continue
      i=mid(M.P,k); v+=w*i[1]*np.asarray(M.Ex[i[0]].todense()).ravel(); k0+=w*i[1]*M.const[i[0]]
    return v,k0
  def scaled(M,kind,ir,m,O): dg=np.array(abs(O[np.arange(m)*(m+1)]).sum(1)).ravel(); s=1/np.sqrt(np.maximum(dg,1e-9)); sc=np.outer(s,s).ravel(); O=(sp.diags(sc*np.triu(np.ones((m,m))).ravel())@O).tocsr(); O.eliminate_zeros(); return [kind,ir,m,(O@M.Ex).tocsr(),O@M.const,s]
  def eblock(M,rec,T,mu,h):
    (base,ir),x0,Z=rec; H=M.H[base,ir]; ms=sg(base)*(mu+spin(base)*h) if base[0]!='t' else -2*h*spin(base)
    O=cblock(H,H['m'],T,ms,Z,x0) if Z is not None else H['C']*.5+up(ms-T*(1+x0-ETA))*H['G']+up(T*math.exp(x0))*H['R']; return M.scaled('e',ir,H['m'],O)
def tangents(M,val,X0,keys):
  nw=[]
  for k in keys:
    h=M.H[k]; m=h['m']; G_,R=[(h[q]@val).reshape(m,m) for q in 'GR']; e=2e-4*np.trace(G_+R)/m
    for x0 in X0: nw.append((k,float(x0),tang(G_+e*np.eye(m),R+e*np.eye(m),x0,0)))
  return nw
def solve_point(M,cf,T,mu,h,rounds,iters,recs=None,start=None,keys=None,lab='',tmax=1e9):
  t0=time.time(); xs=cf.get('xs',[-6,-4,-2,0,2,4,6]); X0=cf.get('X0',[-2,0,2]); keys=keys or M.keys; recs=list(recs) if recs else [(k,float(x),None) for k in keys for x in xs]; pr=Prob(len(M.var),M.B,M.b); ne=len(M.SOS)
  for b in M.SOS: pr.add(b)
  dims=[]
  def put(l):
    for q in l: b=M.eblock(q,T,mu,h); pr.add(b); dims.append(b[2])
  put(recs); r=start; ev=lambda v,z:v[0]@z+v[1]
  for rd in range(rounds+1):
    if rd:
      z=r['z']; val=M.Ex@z+M.const; o=r['off']; w_=[r['X'][o[ne+i]:o[ne+i+1]][[int(j*(2*m-j+1)//2) for j in range(m)]].sum() for i,m in enumerate(dims)]; kp=[i for i,v in enumerate(w_) if v>1e-3]
      Xs=np.concatenate([r['X'][:o[ne]]]+[r['X'][o[ne+i]:o[ne+i+1]] for i in kp]); pr.drop([ne+i for i in range(len(dims)) if i not in set(kp)]); recs=[recs[i] for i in kp]; dims[:]=[dims[i] for i in kp]; nw=tangents(M,val,X0,keys); put(nw); recs+=nw
      kw=dict(X=np.concatenate([Xs,np.zeros(pr.off()[-1]-len(Xs))]),z=r['z'],sig=r['sig'])
    else: kw=dict(z=r['z'],X=r['X'],sig=r['sig']) if r and len(r['X'])==pr.off()[-1] else {}
    r=pr.run(M.cQ,M.cQ0,iters=iters*(2 if rd==rounds else 1),tol=2e-6,tmax=tmax,**kw); z=r['z']
    print('MID%s T %g mu %g h %g round %d blocks %d kappa %.4f/%.4f K %.4f L %.3f M %.2f nu %.4f nd %.4f D %.4f t %.0f'%(lab,T,mu,h,rd,len(pr.F),-r['primal'],-r['dual'],2*ev(M.hop,z),2*ev(M.L,z),2*ev(M.M2,z),ev(M.nu,z),ev(M.nd,z),ev(M.D,z),time.time()-t0),flush=True)
  return r,recs,pr,dims
def main():
  cf=json.load(open(sys.argv[1])); OUT=sys.argv[2]; a4=int(sys.argv[3]); pts=[tuple(map(float,c.split(','))) for c in sys.argv[4].split(';')]; rounds,iters=int(sys.argv[5]),int(sys.argv[6]); os.makedirs(OUT,exist_ok=True); M=Model(cf,a4/4096); recs=start=None
  for T,mu,h in pts:
    r,recs,pr,dims=solve_point(M,cf,T,mu,h,rounds,iters,recs if os.environ.get('WARM') else None); pickle.dump(dict(recs=recs,X=r['X'],z=r['z'],sig=r['sig'],off=r['off'],primal=r['primal'],dual=r['dual'],T=T,mu=mu,h=h,dims=dims),open(OUT+'/p_%g_%g_%g.pkl'%(T,mu,h),'wb'))
if __name__=='__main__': main()
