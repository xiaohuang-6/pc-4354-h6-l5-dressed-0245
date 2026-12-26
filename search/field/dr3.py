"""Relaxation for the dressed gauge step.  kappa_Q(th) = K_x+K_y + 2c^2 D_xx + 2s^2 D_yy + 2sc D_xy + cK cos2th (K_x-K_y),
D_xx = 2 a.L_xx + a.M_xx.a,  B_alpha = singlet two-body operators (odd along the bond direction).
usage: dr.py T mus CH set iter tag X0 rounds th cK "a1,a2;a1,a2" [maxlen]     group by GS (0..7 for 45 degrees without D_xy; 0,1,2,3 for th=0; 0,3 general; 0,3,4,7 for 45)"""
import sys,kms,math,os
from kms import *
from mt import SN,WN,full as fullm,mblock,tang
from dq import dens,swap,add_
OPS=[((0,0),(0,0),(0,0),(1,0)),((0,0),(1,0),(1,0),(1,1)),((0,0),(0,0),(1,0),(0,1)),((0,0),(1,0),(0,0),(1,1)),((0,0),(0,0),(0,0),(1,1))]
def shift(t): mx=min(p[0] for p in t); my=min(p[1] for p in t); return tuple((p[0]-mx,p[1]-my) for p in t)
def orb(t):
  o={}
  for tr in (0,1):
    for ry in (1,-1):
      for rx in (1,-1):
        x,y,z,w=[(rx*p[0],ry*p[1]) for p in t]
        if tr: x,y,z,w=y,x,w,z
        k=min(shift((x,y,z,w)),shift((z,w,x,y))); o[k]=o.get(k,0)+rx
  o={k:v for k,v in o.items() if v}; m=abs(next(iter(o.values()))); return {k:v//m for k,v in o.items()}
def Bop(i):
  d={}
  for t,v in orb(OPS[i]).items(): add_(d,EE(*t),v)
  return [(v,k) for k,v in d.items()]
sw=lambda b:[(v,tuple((t,s_,y,x) for t,s_,x,y in k)) for v,k in b]
J=[(sg,(C(s,i),A(s,j))) for s in (0,1) for sg,i,j in ((1,(0,0),(1,0)),(-1,(1,0),(0,0)))]
def nrm(p):
  d={}; add_(d,p); return [(v,k) for k,v in d.items() if v]
def table(m,xy):
  """densities: L[a], M[a][b] for xx,yy,xy"""
  import pickle,os; f=f'{D}/tab_{m}_{int(xy)}.pkl'
  if os.path.exists(f): return pickle.load(open(f,'rb'))
  Bx=[nrm(Bop(i)) for i in range(m)]; By=[nrm(sw(b)) for b in Bx]; Jy=nrm(sw(J)); cm=lambda b:[(-v,tuple(k)) for v,k in commp(b)]; HBx=[[(-v,k) for v,k in cm(b)] for b in Bx]; HBy=[[(-v,k) for v,k in cm(b)] for b in By]
  ad=lambda *ds:{k:sum(d.get(k,0) for d in ds) for k in set().union(*ds)}
  r=dict(Lxx=[dens(b,J) for b in Bx],Lyy=[dens(b,Jy) for b in By],Mxx={},Myy={},Mxy={})
  for a in range(m):
    for b in range(a+1):
      r['Mxx'][a,b]=ad(dens(Bx[a],HBx[b]),dens(Bx[b],HBx[a])) if a!=b else dens(Bx[a],HBx[a])
      r['Myy'][a,b]=ad(dens(By[a],HBy[b]),dens(By[b],HBy[a])) if a!=b else dens(By[a],HBy[a])
      if xy: r['Mxy'][a,b]=ad(dens(Bx[a],HBy[b]),dens(By[a],HBx[b]),*([dens(Bx[b],HBy[a]),dens(By[b],HBx[a])] if a!=b else []))
  if xy: r['Lxy']=[ad(dens(Bx[a],Jy),dens(By[a],J)) for a in range(m)]
  pickle.dump(r,open(f,'wb')); return r
def more5(SEC,AUX):
  """env X5: list of (sites,kmax,where) with where 'p' positivity, 'e' energy-entropy, 'pe' both; env L5: list of (sites,kmax) whose commutator parts with one hop out enter positivity"""
  for sites,k,wh in eval(os.environ.get('X5','[]')):
    sites=[tuple(p) for p in sites]; w=words('a',sites,k); print('X5',len(w),wh)
    if 'p' in wh: SEC['a1/2']+=w; SEC['c1/2']+=[conj(p) for p in w]
    if 'e' in wh: AUX['a1/2e']+=w; AUX['c1/2e']+=[conj(p) for p in w]
  for sites,k in eval(os.environ.get('L5','[]')):
    sites=[tuple(p) for p in sites]; out=[]
    for p in words('a',sites,k):
      by={}
      for c,m in commp(p):
        o={x[2:] for x in m}-set(sites)
        if o: by.setdefault(tuple(sorted(o)),[]).append((c,m))
      out+=list(by.values())
    out=indep(out); print('L5',len(out)); SEC['a1/2']+=out; SEC['c1/2']+=[conj(p) for p in out]
def main():
  T=float(sys.argv[1]); mus=[float(v) for v in sys.argv[2].split(',')]; CH=eval(sys.argv[3]); st=sys.argv[4]; it=int(sys.argv[5]); tag=sys.argv[6]; X0=[float(v) for v in sys.argv[7].split(',')] if sys.argv[7]!='-' else []; rounds=int(sys.argv[8]); th=math.radians(float(sys.argv[9])); cK=float(sys.argv[10]); AL=[[float(x) for x in v.split(',')] for v in sys.argv[11].split(';')]; xs=[-6,-4,-3,-2,-1,0,1,2,3,4,6]
  spec=SETS[st] if st in SETS else {**SETS[st[0]],**eval(st[1:])}; SEC=comp(spec); AUX=charged(*CH); more5(SEC,AUX); P=make(SEC,tag,verbose=False,aux=AUX,comm=commp); print('blocks',max(len(b[2]) for b in P['blocks']),'moments',len(P['free']),'group',NG,flush=True); rel=relations(P,4)
  tr=np.fromfile(f"{D}/{tag}.bin",dtype=np.int32).reshape(-1,5); stt=np.searchsorted(tr[:,0],np.arange(len(P['blocks'])+1)); H={}
  for b,(nm,ir,rp) in enumerate(P['blocks']):
    if ':' in nm: t=tr[stt[b]:stt[b+1]]; m=len(rp); base,q=nm.split(':'); H[base,ir,q]=fullm(sp.csr_matrix((t[:,4].astype(float),(t[:,1].astype(np.int64)*m+t[:,2],t[:,3])),shape=(m*m,len(P['mons']))),m); H[base,ir,'m']=m
  del tr; keys=sorted({k[:2] for k in H}); na=max(map(len,AL)); xy=NG in (2,) or GS==[0,3,4,7]; tb=table(na,xy); i1=mid(P,())[0]
  def lin(d,Ex,const):
    v=np.zeros(Ex.shape[1]); k0=0.
    for k,w in d.items():
      if not k: k0+=w; continue
      i=mid(P,k)
      if i is None: raise SystemExit(f'moment {k} is outside the set')
      v+=w*i[1]*np.asarray(Ex[i[0]].todense()).ravel(); k0+=w*i[1]*const[i[0]]
    return v,k0
  for mu in mus:
    bl0,c_,c0_,var,vec,cs=assembleK(P,0,T,mu,xs); Bm,Bb=assembleB(P,rel,var,n=0); Bm,Bb=clean(Bm,Bb,bl0); R_=[];C_=[];V_=[];const=np.zeros(len(P['mons']))
    for k,e in P['full'].items():
      for a,b in e.items():
        if a==i1: const[k]+=float(b)
        else: R_.append(k);C_.append(var[a]);V_.append(float(b))
    Ex=sp.csr_matrix((V_,(R_,C_)),shape=(len(P['mons']),len(var))); hop=lambda e:{(C(0,(0,0)),A(0,e)):4.}; Kx,Ky=lin(hop((1,0)),Ex,const),lin(hop((0,1)),Ex,const)
    V={}
    for q in ('xx','yy')+(('xy',) if xy else ()):
      for a in range(na): V['L'+q,a]=lin(tb['L'+q][a],Ex,const)
      for a in range(na):
        for b in range(a+1): V['M'+q,a,b]=lin(tb['M'+q][a,b],Ex,const)
    X=None; w={'xx':2*math.cos(th)**2,'yy':2*math.sin(th)**2,'xy':math.sin(2*th)}; c2=math.cos(2*th)
    for al in AL:
      ob=[(Kx,1+cK*c2),(Ky,1-cK*c2)]+[(V['L'+q,a],w[q]*2*al[a]) for q in w if ('L'+q,0) in V for a in range(len(al))]+[(V['M'+q,a,b],w[q]*al[a]*al[b]) for q in w if ('L'+q,0) in V for a in range(len(al)) for b in range(a+1)]
      c=-sum(f*v[0] for v,f in ob); c0=-sum(f*v[1] for v,f in ob); extra=[]; PL=eval(os.environ['PL']).get(mu) if 'PL' in os.environ else None
      for rd in range(rounds+1):
        r=admm(bl0+extra,c,c0,iters=it,verbose=10**6,relax=1.7,tol=1e-6,B=Bm,Bb=Bb); z=r['z']; val=Ex@z+const; ev=lambda v:v[0]@z+v[1]
        g=np.array([sum(w[q]*ev(V['L'+q,a]) for q in ('xx','yy')) for a in range(na)]); Mq=np.array([[sum(w[q]*ev(V['M'+q,max(a,b),min(a,b)])*(1 if a==b else .5) for q in ('xx','yy')) for b in range(na)] for a in range(na)])
        print('RESULT dr3',os.environ.get('X5',''),os.environ.get('L5',''),st,CH,'T',T,'mu',mu,'th %.1f cK %g'%(math.degrees(th),cK),'a',al,'round',rd,'kappa %.4f/%.4f'%(-r['primal'],-r['dual']),'Kx %.4f Ky %.4f n %.4f D %.4f'%(ev(Kx),ev(Ky),2*val[mid(P,((0,0,0,0),(1,0,0,0)))[0]],vec[1]@z+cs[1]),'L',np.round(g,3).tolist(),'M',np.round(Mq,2).tolist(),'best a',np.round(-np.linalg.solve(Mq+1e-6*np.eye(na),g),4).tolist(),'t %.0f'%r['t'],flush=True)
        import pickle; pickle.dump(dict(mons=P['mons'],val=val,mu=mu,T=T,al=al,kappa=-r['primal']),open(f'../done/{tag}_{mu}_{len(al)}_{rd}.pkl','wb'))
        if PL is not None:
          Nq=64; kk=2*np.pi*np.arange(Nq)/Nq; kx,ky=np.meshgrid(kk,kk); H1={}
          for x in range(0,8):
            for y in range(0,x+1):
              i=mid(P,((0,0,0,0),(1,0,x,y))) if x else mid(P,((0,0,0,0),(1,0,0,0)))
              if i: H1[x,y]=(i[0]*1,i[1],sum(np.cos(kx*a+ky*b) for a,b in {(sx*u,sy*v) for u,v in ((x,y),(y,x)) for sx in (1,-1) for sy in (1,-1)}))
          nk=sum(val[i]*sg*w_ for i,sg,w_ in H1.values()); f=np.clip(nk,3e-3,1-3e-3); ek=np.log(1/f-1); co={q:(ek*w_).mean()/(w_**2).mean() for q,(i,sg,w_) in H1.items()}; et=sum(co[q]*w_ for q,(i,sg,w_) in H1.items())
          sG=2*np.mean(-f*np.log(f)-(1-f)*np.log(1-f)); s_=lambda v:2*sum(co[q]*(w_*w_).mean()*sg*v(i) for q,(i,sg,w_) in H1.items()); k0=2*np.mean(np.log1p(np.exp(-et))); ro=mid(P,((0,0,0,0),(1,0,0,0)))[0]
          row=(Kx[0]+Ky[0]-8*vec[1])/T+2*mu/T*np.asarray(Ex[ro].todense()).ravel()+s_(lambda i:np.asarray(Ex[i].todense()).ravel()); cst=(Kx[1]+Ky[1]-8*cs[1])/T+2*mu/T*const[ro]+s_(lambda i:const[i])+k0-PL/T
          H_=-(ev(Kx)+ev(Ky))+8*(vec[1]@z+cs[1])-2*mu*val[ro]; print('   entropy needed %.3f, Gaussian bound %.3f, new cut value %.3f'%((PL+H_)/T,sG,row@z+cst),flush=True); sc=1/np.linalg.norm(row); extra.append(['th','A1',1,sp.csr_matrix(row[None,:]*sc),np.array([cst*sc]),np.array([1.])])
        if rd==rounds: continue
        for base,ir in keys:
          m=H[base,ir,'m']; G_,R=[(H[base,ir,q]@val).reshape(m,m) for q in 'GR']; ch={'a':1,'c':-1}.get(base[0],0); e=2e-4*np.trace(G_+R)/m
          for x0 in X0:
            Z=tang(G_+e*np.eye(m),R+e*np.eye(m),x0,0); O=mblock(H[base,ir,'G'],H[base,ir,'C'],H[base,ir,'R'],m,T,mu,ch,Z,x0)
            dg=np.array(abs(O[np.arange(m)*(m+1)]).sum(1)).ravel(); s=1/np.sqrt(np.maximum(dg,1e-9)); sc=np.outer(s,s).ravel(); O=sp.diags(sc)@O; extra.append(['mt',ir,m,(O@Ex).tocsr(),O@const,s])
if __name__=='__main__': main()
