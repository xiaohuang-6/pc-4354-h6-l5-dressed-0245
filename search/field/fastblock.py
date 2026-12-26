"""Dense assembly of the matrix form of the energy-entropy blocks: the same blocks as cblock of cellrun4/5, by congruences of tensors."""
import math,numpy as np,scipy.sparse as sp
from mt import SN,WN
class Key:
  def __init__(s,H_,Ex,const,up,ETA):
    m=s.m=H_['m']; s.H=H_; s.up=up; s.ETA=ETA; L={q:(H_[q]@Ex).tocsr() for q in 'GCR'}; s.cols=np.unique(np.concatenate([x.indices for x in L.values()])); s.nz=Ex.shape[1]; s.L=L; s.c={q:(H_[q]@const).reshape(m,m) for q in 'GCR'}
    ii,jj=np.triu_indices(m); s.ii,s.jj,s.q=ii,jj,ii*m+jj; s.w=np.where(ii==jj,1.,np.sqrt(2.))
  def tensors(s): return {q:np.concatenate([s.L[q][:,s.cols].toarray().reshape(s.m,s.m,-1),s.c[q][:,:,None]],axis=2) for q in 'GCR'}     # last entry: constant
  def block(s,tn,T,mu,Z,x0):
    """returns F (weighted, scaled upper triangle on s.cols), f0, scale"""
    m=s.m; up=s.up; G,Cc,R=[tn[q] for q in 'GCR']; w0=WN[0]; c=x0-s.ETA+w0; ex=math.exp(x0); a0,b0=up(mu-T*c),up(T*w0*ex); H_=s.H; di=np.arange(m)*(m+1)
    O=.5*Cc+a0*G+b0*R; row=H_['C'][di]*.5+a0*H_['G'][di]+b0*H_['R'][di]; K=lambda a:sp.csr_matrix(np.einsum('ai,bi->iab',a,a).reshape(m,m*m))
    for s_,w,z in zip(SN[1:],WN[1:],Z):
      z=np.where(abs(z)<1e-10,0,z); al,be,ga=up(T*w/s_),up(-T*w),up(T*w*ex); y=np.eye(m)-z
      left=lambda A:(z.T@A.reshape(m,-1)).reshape(A.shape); right=lambda A:np.einsum('ijk->ikj',np.einsum('ijk->ikj',A)@z) if 0 else (np.swapaxes(A,1,2)@z).swapaxes(1,2)
      zG=left(G); O+=al*G-al*(zG+zG.swapaxes(0,1))+(al+be)*right(zG)+ga*right(left(R)); kz=K(z); row=row+al*(K(y)@H_['G'])+be*(kz@H_['G'])+ga*(kz@H_['R'])
    dg=np.asarray(abs(row).sum(1)).ravel(); sc=1/np.sqrt(np.maximum(dg,1e-9)); F=O[s.ii,s.jj]*(sc[s.ii]*sc[s.jj]*s.w)[:,None]; return F[:,:-1],F[:,-1],sc
