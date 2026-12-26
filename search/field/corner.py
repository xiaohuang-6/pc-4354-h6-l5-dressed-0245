"""corner.py CONF PKL a4096 "T,mu,h;..." iters [sym]     keeps the energy-entropy vectors of a solved point and completes the identity at other points (T,mu,h).
sym: average with the spin-flipped certificate, so that a cell -h0 <= h <= h0 needs only the corners with h = h0.  Floating point; prints primal/dual and dual + rest."""
from hrun import *
def pull(H_,Fj,T,mu,x0):
  g=lambda a:(a.T@a).ravel(); f=Fj[:,0]; Y=g(f); ex=math.exp(x0)
  if Fj.shape[1]==1: return H_['C'].T@Y*.5+up(mu-T*(1+x0-ETA))*(H_['G'].T@Y)+up(T*ex)*(H_['R'].T@Y)
  w0=WN[0]; a=up(mu-T*(x0-ETA+w0))*Y; b=up(T*w0*ex)*Y
  for j,(s,w) in enumerate(zip(SN[1:],WN[1:])): z=Fj[:,1+j]; gz=g(z); a=a+up(T*w/s)*g(f-z)+up(-T*w)*gz; b=b+up(T*w*ex)*gz
  return H_['C'].T@Y*.5+H_['G'].T@a+H_['R'].T@b
def tri(m): ii,jj=np.triu_indices(m); return ii,jj,np.where(ii==jj,1.,np.sqrt(2.)),ii*m+jj
class Corners:
  def __init__(C,M):
    C.M=M; C.GB=[M.scaled('G',k[1],M.H[k]['m'],M.H[k]['G']) for k in M.keys]; C.sos=M.SOS+C.GB; n=len(M.var); use=np.zeros(n,bool)
    for b in C.sos: use[np.unique(b[3].indices)]=True
    C.use=use; Bd=M.B.toarray(); u,s,_=np.linalg.svd(Bd[:,~use],full_matrices=True) if (~use).any() else (np.eye(len(Bd)),np.zeros(0),0); r=int((s>1e-9*max(1,s.max(initial=0))).sum()); U_=u[:,r:]; B2=U_.T@Bd[:,use]; b2=U_.T@M.b; u,s,vt=np.linalg.svd(B2,full_matrices=False); r=int((s>1e-8*s.max(initial=1)).sum()); b2=(u[:,:r].T@b2)/s[:r]; B2=vt[:r].copy(); B2[abs(B2)<1e-12]=0
    print('variables in squares',int(use.sum()),'of',n,'relations',r,flush=True); C.Q=Prob(int(use.sum()),sp.csr_matrix(B2),b2)
    for b in C.sos: C.Q.add(b[:3]+[b[3][:,use]]+b[4:])
    C.pinvB=np.linalg.pinv(M.B.T.toarray(),rcond=1e-10)
  def load(C,recs,X,off,dims,scales):
    M=C.M; ne=len(M.SOS); C.Fs=[]
    for q,(rec,m) in enumerate(zip(recs,dims)):
      ii,jj,w,_=tri(m); v=X[off[ne+q]:off[ne+q+1]]/w; Y=np.zeros((m,m)); Y[ii,jj]=v; Y[jj,ii]=v; e,Q=np.linalg.eigh(Y); e=np.maximum(e,0); k=e>1e-9*max(1e-3,e.max())
      if not k.any(): continue
      F0=(Q[:,k]*np.sqrt(e[k])).T*scales[q]; Z=rec[2]; C.Fs.append((rec[0],rec[1],np.stack([F0]+([F0@np.where(abs(y)<1e-10,0,y).T for y in Z] if Z is not None else []),axis=1)))
  def symm(C): s=lambda k:(k[0][:-1]+('d' if k[0][-1]=='u' else 'u'),k[1]); C.Fs=[(k,x,F/math.sqrt(2)) for k,x,F in C.Fs]+[(s(k),x,F/math.sqrt(2)) for k,x,F in C.Fs]
  def vE(C,T,mu,h): return sum(pull(C.M.H[k],F,T,sg(k[0])*(mu+spin(k[0])*h) if k[0][0]!='t' else -2*h*spin(k[0]),x) for k,x,F in C.Fs)
  def At(C,X): off=C.Q.off(); return sum(b[3][tri(b[2])[3]].T@(X[off[i]:off[i+1]]*tri(b[2])[2]) for i,b in enumerate(C.sos))
  def start(C,T,mu,h,X,z,sig):
    M=C.M; n0=sum(b[2]*(b[2]+1)//2 for b in M.SOS); C.X=np.concatenate([X[:n0],np.zeros(sum(b[2]*(b[2]+1)//2 for b in C.GB))]); C.z=z[C.use]; C.sig=sig; C.l0=C.pinvB@(M.cQ-M.Ex.T@C.vE(T,mu,h)-C.At(C.X))
  def run(C,T,mu,h,iters):
    M=C.M; v=C.vE(T,mu,h); cc=M.cQ-M.Ex.T@v; cc0=M.cQ0-v@M.const; c1=cc-M.B.T@C.l0; q=C.Q.run(c1[C.use],cc0+C.l0@M.b,iters=iters,tol=1e-6,X=C.X,z=C.z,sig=C.sig)
    for f,k in((3.,150),(3.,150)): q=C.Q.run(c1[C.use],cc0+C.l0@M.b,iters=k,adapt=10**9,tol=1e-9,X=q['X'],z=q['z'],sig=q['sig']/f)
    X=q['X']; r0=cc-C.At(X); lm=C.pinvB@r0; res=r0-M.B.T@lm; off=C.Q.off(); du=cc0-sum(X[off[i]:off[i+1]]@(b[4][tri(b[2])[3]]*tri(b[2])[2]) for i,b in enumerate(C.sos))+lm@M.b; C.X=X; C.z=q['z']; C.sig=q['sig']*9
    return -q['primal'],-du,abs(res).sum()
def main():
  cf=json.load(open(sys.argv[1])); t0=time.time(); d=pickle.load(open(sys.argv[2],'rb')); M=Model(cf,int(sys.argv[3])/4096); C=Corners(M); sc=[M.eblock(r,d['T'],d['mu'],d['h'])[5] for r in d['recs']]
  C.load(d['recs'],d['X'],d['off'],d['dims'],sc)
  if 'sym' in sys.argv: C.symm()
  C.start(d['T'],d['mu'],d['h'],d['X'],d['z'],d['sig'])
  for c in sys.argv[4].split(';'):
    T,mu,h=map(float,c.split(',')); p,du,r=C.run(T,mu,h,int(sys.argv[5])); print('CORNER from (%g,%g,%g)%s at T %g mu %g h %g primal/dual %.4f/%.4f rest %.4f estimate %.4f t %.0f'%(d['T'],d['mu'],d['h'],' sym' if 'sym' in sys.argv else '',T,mu,h,p,du,r,du+r,time.time()-t0),flush=True)
if __name__=='__main__': main()
