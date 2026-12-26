# matrix tangents for the energy-entropy inequality: T*( x0 G + sum_j w_j/s_j [Z_j' G + G Z_j - Z_j'((1-s_j)G + s_j e^{x0} R)Z_j - G] + w_0 (G - e^{x0} R) ) <= C + ch mu G
import sys,kms
from kms import *
from numpy.polynomial import legendre as Lg
def radau(n):
  """Gauss-Radau on [0,1] with a node at 0"""
  from scipy.special import roots_jacobi
  x,w=roots_jacobi(n-1,0,1); s=(x+1)/2; wj=w/ (1+x); s=np.r_[0,s]; w0=2/n**2; return s,np.r_[w0,wj]/2
SN,WN=radau(8); r=np.array([.01,.3,1.,5.,80.]); assert abs(WN.sum()-1)<1e-12
def full(Mm,m):
  Mm=Mm.tocoo(); i,j=Mm.row//m,Mm.row%m; o=i!=j; return sp.csr_matrix((np.r_[Mm.data,Mm.data[o]],(np.r_[Mm.row,j[o]*m+i[o]],np.r_[Mm.col,Mm.col[o]])),shape=Mm.shape)
def mblock(G,Cc,R,m,T,mu,ch,Z,x0):
  I=sp.identity(m*m,format='csr'); one=np.eye(m); O=Cc*.5+ch*mu*G; O=O-T*(x0*G+WN[0]*(G-math.exp(x0)*R))
  for s,w,z in zip(SN[1:],WN[1:],Z):
    z=np.where(abs(z)<1e-10,0,z); zl=sp.csr_matrix(np.kron(z.T,one)); zr=sp.csr_matrix(np.kron(one,z.T)); zz=sp.csr_matrix(np.kron(z.T,z.T))
    O=O-T*w/s*((zl+zr)@G-zz@((1-s)*G+s*math.exp(x0)*R)-G)
  return O
def tang(G,R,x0,e): m=len(G); return [np.linalg.solve((1-s)*G+s*math.exp(x0)*R+e*np.eye(m),G) for s in SN[1:]]
def main():
  T=float(sys.argv[1]); mus=[float(v) for v in sys.argv[2].split(',')]; CH=eval(sys.argv[3]); st=sys.argv[4]; it=int(sys.argv[5]); tag=sys.argv[6]; X0=[float(v) for v in sys.argv[7].split(',')]; rounds=int(sys.argv[8]); xs=[-6,-4,-3,-2,-1,0,1,2,3,4,6]
  P=make(comp(SETS[st]),tag,verbose=False,aux=charged(*CH),comm=commp); rel=relations(P,4); tr=np.fromfile(f"{D}/{tag}.bin",dtype=np.int32).reshape(-1,5); stt=np.searchsorted(tr[:,0],np.arange(len(P['blocks'])+1)); H={}
  for b,(nm,ir,rp) in enumerate(P['blocks']):
    if ':' in nm: t=tr[stt[b]:stt[b+1]]; m=len(rp); base,q=nm.split(':'); H[base,ir,q]=full(sp.csr_matrix((t[:,4].astype(float),(t[:,1].astype(np.int64)*m+t[:,2],t[:,3])),shape=(m*m,len(P['mons']))),m); H[base,ir,'m']=m
  keys=sorted({k[:2] for k in H})
  for mu in mus:
    bl0,c,c0,var,vec,cs=assembleK(P,0,T,mu,xs); Bm,Bb=assembleB(P,rel,var,n=0); Bm,Bb=clean(Bm,Bb,bl0); i1=mid(P,())[0]
    R_=[];C_=[];V_=[];const=np.zeros(len(P['mons']))
    for k,e in P['full'].items():
      for a,b in e.items():
        if a==i1: const[k]+=float(b)
        else: R_.append(k);C_.append(var[a]);V_.append(float(b))
    Ex=sp.csr_matrix((V_,(R_,C_)),shape=(len(P['mons']),len(var))); extra=[]; X=z=None
    for rd in range(rounds+1):
      bl=bl0+extra; r=admm(bl,c,c0,iters=it,verbose=10**6,relax=1.7,tol=1e-6,B=Bm,Bb=Bb); z=r['z']; val=Ex@z+const; n=2*val[mid(P,((0,0,0,0),(1,0,0,0)))[0]]
      print('RESULT mt',st,CH,'T',T,'mu',mu,'round',rd,'kappa %.4f/%.4f'%(-r['primal'],-r['dual']),'n %.4f D %.4f'%(n,vec[1]@z+cs[1]),'t %.0f'%r['t'],flush=True)
      if rd==rounds: break
      for base,ir in keys:
        m=H[base,ir,'m']; G,R=[(H[base,ir,q]@val).reshape(m,m) for q in 'GR']; ch=1 if base[0]=='a' else -1; e=2e-4*np.trace(G+R)/m
        for x0 in X0:
          Z=tang(G+e*np.eye(m),R+e*np.eye(m),x0,0); O=mblock(H[base,ir,'G'],H[base,ir,'C'],H[base,ir,'R'],m,T,mu,ch,Z,x0)
          dg=np.array(abs(O[np.arange(m)*(m+1)]).sum(1)).ravel(); s=1/np.sqrt(np.maximum(dg,1e-9)); sc=np.outer(s,s).ravel(); O=sp.diags(sc)@O; extra.append(['mt',ir,m,(O@Ex).tocsr(),O@const,s])
if __name__=='__main__': main()
