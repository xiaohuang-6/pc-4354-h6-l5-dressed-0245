"""The splitting method of solve.py with the constraint matrix kept block by block: blocks are added and dropped, the normal matrix is updated, and
the factorisation is reused.  Memory: one copy of the blocks."""
import time,numpy as np,scipy.sparse as sp,scipy.sparse.linalg as sl
class Prob:
  def __init__(s,nz,B,Bb): s.nz=nz; s.F=[]; s.f0=[]; s.W=[]; s.N=sp.csr_matrix((nz,nz)); s.B,s.Bb=B,Bb; s.lu=None; s.BBt=(B@B.T).toarray(); s.acc={}; s.tag=[]
  def add(s,b):                                               # b = [name,irrep,m,Fz,f0,scale]
    m=b[2]; ii,jj=np.triu_indices(m); q=ii*m+jj; w=np.where(ii==jj,1.,np.sqrt(2.)); F=(sp.diags(w)@b[3][q]).tocsr().astype(float); F.sort_indices(); s.F.append(F); s.f0.append(b[4][q]*w); s.W.append((m,ii,jj,w,q,q//m+(q%m)*m)); s.N=s.N+F.T@F; s.lu=None; s.tag.append(None)
  def add_dense(s,m,cols,Fd,f0,tag):                          # blocks with the same tag share their columns: dense accumulation
    ii,jj=np.triu_indices(m); q=ii*m+jj; w=np.where(ii==jj,1.,np.sqrt(2.)); r,k=np.nonzero(Fd); s.F.append(sp.csr_matrix((Fd[r,k],(r,cols[k])),shape=(len(q),s.nz))); s.f0.append(f0); s.W.append((m,ii,jj,w,q,q//m+(q%m)*m)); s.tag.append(tag); s.lu=None
    if tag not in s.acc: s.acc[tag]=[cols,np.zeros((len(cols),)*2)]
    s.acc[tag][1]+=Fd.T@Fd
  def drop(s,idx):
    for i in sorted(idx,reverse=True):
      if s.tag[i] is None: s.N=s.N-s.F[i].T@s.F[i]
      else: c,A=s.acc[s.tag[i]]; Fd=s.F[i][:,c].toarray(); A-=Fd.T@Fd
      del s.F[i],s.f0[i],s.W[i],s.tag[i]
    s.lu=None
  def off(s): return np.cumsum([0]+[len(f) for f in s.f0])
  def factor(s):
    if s.lu is None:
      N=(s.N+1e-6*sp.identity(s.nz)).tocsr()
      for c,A in s.acc.values(): r,k=np.nonzero(abs(A)>1e-15); N=N+sp.csr_matrix((A[r,k],(c[r],c[k])),shape=N.shape)
      s.lu=sl.splu(N.tocsc(),permc_spec='MMD_AT_PLUS_A',options=dict(SymmetricMode=True),diag_pivot_thresh=0.); del N; s.NB=s.lu.solve(s.B.T.toarray()); s.K=np.linalg.pinv(s.B@s.NB,rcond=1e-11,hermitian=True)
  def run(s,c,c0,iters,sig=1.,tol=1e-7,X=None,z=None,relax=1.7,adapt=60,every=20,tmax=1e9):
    t0=time.time(); s.factor(); t1=time.time()-t0; off=s.off(); b0=np.concatenate(s.f0); eps=1e-6; nb0=np.linalg.norm(b0); nc=np.linalg.norm(c)
    mA=lambda v:np.concatenate([F@v for F in s.F])
    def mAt(x):
      o=np.zeros(s.nz)
      for i,F in enumerate(s.F): o+=F.T@x[off[i]:off[i+1]]
      return o
    def solveN(r): y=s.lu.solve(r); return y-s.NB@(s.K@(s.B@y-s.Bb))
    def split(V):
      P=np.empty_like(V)
      for a,(m,ii,jj,w,q,qt) in enumerate(s.W):
        v=V[off[a]:off[a+1]]/w; M=np.empty(m*m); M[q]=v; M[qt]=v; M=M.reshape(m,m); e,Q=np.linalg.eigh(M); k=int((e>0).sum()); R=(Q[:,m-k:]*e[m-k:])@Q[:,m-k:].T if 2*k<m else M-(Q[:,:m-k]*e[:m-k])@Q[:,:m-k].T; P[off[a]:off[a+1]]=R.ravel()[q]*w
      return P
    if z is None: X=np.zeros(len(b0)); z=np.zeros(s.nz); S=np.zeros(len(b0))
    else: X=X.copy(); S=b0+mA(z)
    for it in range(1,iters+1):
      z=solveN(mAt(S-b0+X/sig)-c/sig+eps*z); Y=b0+mA(z); Yr=relax*Y+(1-relax)*S if it>1 else Y; V=Yr-X/sig; S=split(V); X=sig*(S-V)
      if it%every==0 or it==iters:
        pr=np.linalg.norm(Y-S)/(1+nb0); r=c-mAt(X); lam=np.linalg.lstsq(s.BBt,s.B@r,rcond=1e-12)[0]; r=r-s.B.T@lam; dr=np.linalg.norm(r)/(1+nc); po=c@z+c0; du=c0-X@b0+lam@s.Bb
        if (pr<tol and dr<tol) or time.time()-t0>tmax: break
        if it%adapt==0: sig*=1.5 if pr>4*dr else 1/1.5 if dr>4*pr else 1.
    print(f'  run {it} iterations, primal {-po:.6f} dual {-du:.6f} pr {pr:.1e} dr {dr:.1e} sig {sig:.2g}, nnz {sum(F.nnz for F in s.F)/1e6:.0f}M, factor {t1:.0f}s, total {time.time()-t0:.0f}s',flush=True)
    return dict(primal=po,dual=du,X=X,z=z,off=off,sig=sig,it=it,t=time.time()-t0)
