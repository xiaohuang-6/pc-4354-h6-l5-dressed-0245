import numpy as np,scipy.sparse as sp,time
from build import *
def assemble(P,U=8.,n=7/8):
  """M_b(z)=F0+sum z_k F_k for scaled symmetric blocks; z = independent moments except 1 and density; objective c.z"""
  full,free=P['full'],P['free']; i1=mid(P,())[0]; ro=mid(P,((0,0,0,0),(1,0,0,0)))[0]; fixed={i1:1.,ro:n/2}
  var={k:i for i,k in enumerate([k for k in free if k not in fixed])}; nz=len(var)
  # expansion matrix mon -> z, const
  R=[];Cc=[];V=[];const=np.zeros(len(P['mons']))
  for k,e in full.items():
    for a,b in e.items():
      if a in fixed: const[k]+=float(b)*fixed[a]
      else: R.append(k);Cc.append(var[a]);V.append(float(b))
  Ex=sp.csr_matrix((V,(R,Cc)),shape=(len(P['mons']),nz))
  tr=np.memmap(f"{D}/{P['tag']}.bin",dtype=np.int32,mode='r').reshape(-1,5); bid=np.array(tr[:,0]); st=np.searchsorted(bid,np.arange(len(P['blocks'])+1)); del bid; blocks=[]
  for b,(nm,ir,r) in enumerate(P['blocks']):
    t=np.array(tr[st[b]:st[b+1]]); m=len(r); idx=t[:,1].astype(np.int64)*m+t[:,2]
    Mm=sp.csr_matrix((t[:,4].astype(float),(idx,t[:,3])),shape=(m*m,len(P['mons'])))
    Fz=(Mm@Ex).tocsr(); F0=Mm@const
    # scale by typical diagonal: use constant part of coefficient norm
    dg=np.array(abs(Mm[np.arange(m)*(m+1)]).sum(1)).ravel(); s=1/np.sqrt(np.maximum(dg,1e-9))
    sc=np.outer(s,s).ravel(); blocks.append([nm,ir,m,sp.diags(sc)@Fz,F0*sc,s])
  del tr; os.remove(f"{D}/{P['tag']}.bin")
  hop=mid(P,((0,0,0,0),(1,0,0,1))); do=mid(P,((0,0,0,0),(0,1,0,0),(1,0,0,0),(1,1,0,0))); c=np.zeros(nz); c0=0
  for (k,sg),w in((hop,-8.),(do,-U)):   # c+_u c+_d c_u c_d = -n_u n_d
    e=Ex[k]; c+=w*sg*np.asarray(e.todense()).ravel(); c0+=w*sg*const[k]
  return blocks,c,c0,var
def admm(blocks,c,c0,iters=2000,sig=1.,tol=1e-7,gpu=False,verbose=200,X=None,z=None,B=None,Bb=None,S=None,tmax=1e9,relax=1.6,adapt=60,big=200):
  """min c.z s.t. F0+Fz>=0, B z=Bb ; dual X>=0, F^T X + B^T lam = c ; bound c0-<X,F0>+lam.Bb-(n/2)|r|_1.  Arrays live on the host; the GPU does
  the sparse products and the eigendecompositions of blocks with dimension >= big"""
  import scipy.sparse.linalg as sl
  if gpu: import cupy as cp,cupyx.scipy.sparse as xs
  t0=time.time(); W=[];Fl=[];F0=[]
  for nm,ir,m,Fz,f0,s in blocks:   # upper triangle stored; off-diagonal weight sqrt 2
    ii,jj=np.triu_indices(m); q=ii*m+jj; w=np.where(ii==jj,1.,np.sqrt(2.)); Fl.append(sp.diags(w)@Fz[q]); F0.append(f0[q]*w); W.append((m,ii,jj,w,q,q//m+(q%m)*m))
  A=sp.vstack(Fl).tocsr(); del Fl; b0=np.concatenate(F0); At=A.T; N=(At@A).tocsc(); nz=A.shape[1]; off=np.cumsum([0]+[len(f) for f in F0]); nb0=np.linalg.norm(b0); nc=np.linalg.norm(c)
  if gpu:
    Ag=xs.csr_matrix(A); Atg=xs.csr_matrix(At); mA=lambda v:(Ag@cp.asarray(v)).get(); mAt=lambda v:(Atg@cp.asarray(v)).get()
  else: mA=lambda v:A@v; mAt=lambda v:At@v
  eps=1e-6; lu=sl.splu(N+eps*sp.identity(nz,format='csc'),permc_spec='MMD_AT_PLUS_A',options=dict(SymmetricMode=True),diag_pivot_thresh=0.)
  print('nnz A',A.nnz,'N',N.nnz,'L',lu.L.nnz,'setup',round(time.time()-t0),flush=True)
  if B is not None: BBt=(B@B.T).toarray(); NB=lu.solve(B.T.toarray()); K=np.linalg.pinv(B@NB,rcond=1e-11,hermitian=True)
  def solveN(r):
    y=lu.solve(r); return y if B is None else y-NB@(K@(B@y-Bb))
  X=np.zeros(A.shape[0]) if X is None else X.copy(); z=np.zeros(nz) if z is None else z.copy(); S=np.zeros(A.shape[0]) if S is None else b0+mA(z); best=-9
  def split(V):
    P_=np.empty_like(V)
    for a,(m,ii,jj,w,q,qt) in enumerate(W):
      v=V[off[a]:off[a+1]]/w; M=np.empty(m*m); M[q]=v; M[qt]=v; M=M.reshape(m,m); g=gpu and m>=big; xp=cp if g else np
      if g: M=cp.asarray(M)
      e,Q=xp.linalg.eigh(M); k=int((e>0).sum())
      R=(Q[:,m-k:]*e[m-k:])@Q[:,m-k:].T if 2*k<m else M-(Q[:,:m-k]*e[:m-k])@Q[:,:m-k].T
      if g: R=R.get()
      P_[off[a]:off[a+1]]=R.ravel()[q]*w
    return P_
  for it in range(1,iters+1):
    z=solveN(mAt(S-b0+X/sig)-c/sig+eps*z); Y=b0+mA(z); Yr=relax*Y+(1-relax)*S if it>1 else Y
    V=Yr-X/sig; S=split(V); X=sig*(S-V)
    if it%20==0 or it==iters:
      pr=np.linalg.norm(Y-S)/(1+nb0); r=c-mAt(X); lam=None if B is None else np.linalg.lstsq(BBt,B@r,rcond=1e-12)[0]; r=r if B is None else r-B.T@lam; dr=np.linalg.norm(r)/(1+nc)
      po=c@z+c0; du=c0-X@b0+(0 if B is None else lam@Bb); lb=du-.4375*np.abs(r).sum(); best=max(best,lb)
      if it%verbose==0 or it==iters: print(f'it {it} primal {po:.6f} dual {du:.6f} bound {lb:.5f} best {best:.5f} pr {pr:.1e} dr {dr:.1e} sig {sig:.2g} t {time.time()-t0:.0f}',flush=True)
      if (pr<tol and dr<tol) or time.time()-t0>tmax: break
      if it%adapt==0: sig*=1.5 if pr>4*dr else 1/1.5 if dr>4*pr else 1.
  return dict(primal=po,dual=du,lb=lb,X=X,z=z,off=off,sig=sig,lam=lam,it=it,t=time.time()-t0)
