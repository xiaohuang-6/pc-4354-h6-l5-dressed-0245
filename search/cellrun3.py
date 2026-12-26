"""cellrun3.py: dressed relaxation on cells, matrix tangents, warm starts, integer certificates for check_dressed.py
usage: cellrun3.py CONF OUT a4096 "T1,T2,m1,m2;..." rounds iters     CONF = JSON file {st,CH,X5,tag,xs,X0}
Resumable: a finished cell is skipped; the tangents of the last round are kept in OUT/seed.pkl and start the next cell."""
import sys,os,json,pickle,math,time
from dr import *
from dr3 import more5
import kms
SH=34; QC=1<<24; ETA=1e-9; up=lambda v:math.ceil(v*QC)/QC
def cblock(H_,m,ce,ch,Z,x0):
  """matrix form of the energy-entropy expression, with the cell coefficients of the checker"""
  T1,T2,m1,m2=ce; G,Cc,R=[H_[q] for q in 'GCR']; one=np.eye(m); mu=m2 if ch>0 else -m1; w0=WN[0]; c=x0-ETA+w0; ex=math.exp(x0)
  O=Cc*.5+up(mu-min(T1*c,T2*c))*G+up(T2*w0*ex)*R
  for s,w,z in zip(SN[1:],WN[1:],Z):
    z=np.where(abs(z)<1e-10,0,z); y=one-z; k=lambda a:sp.csr_matrix(np.kron(a.T,a.T))
    zz=k(z); O=O+up(T2*w/s)*(k(y)@G)+up(-T1*w)*(zz@G)+up(T2*w*ex)*(zz@R)
  return O
def export(P,fn):
  secs=[]
  for (nm,ir,r),ty in zip(P['blocks'],P['types']):
    base,q=nm.split(':') if ':' in nm else (nm,'')
    if q in('G','R'): continue
    secs.append(dict(kind='eeb' if q else 'sos',name=base,H=IR[ir],irrep=ir,ops=[[[int(c),[list(map(int,o)) for o in m]] for c,m in p] for p in r]))
  json.dump(dict(U=8,blocks=secs,stationary=[[list(o) for o in m] for m in P['relmon']]),open(fn,'w'))
def main():
  cf=json.load(open(sys.argv[1])); OUT=sys.argv[2]; a4=int(sys.argv[3]); cells=[tuple(map(float,c.split(','))) for c in sys.argv[4].split(';')]; rounds,iters=int(sys.argv[5]),int(sys.argv[6]); os.makedirs(OUT,exist_ok=True)
  tag=cf['tag']; xs=cf.get('xs',[-6,-4,-3,-2,-1,0,1,2,3,4,6]); X0=cf.get('X0',[-2,0,2]); al=a4/4096; os.environ['X5']=repr(cf.get('X5',[])); st=cf['st']
  SEC=comp({**SETS[st[0]],**eval(st[1:] or '{}')}); AUX=charged(*eval(cf['CH'])); more5(SEC,AUX); P=make(SEC,tag,verbose=False,aux=AUX,comm=commp); print('blocks',max(len(b[2]) for b in P['blocks']),'moments',len(P['free']),flush=True); rel=relations(P,4)
  if not os.path.exists(OUT+'/ops.json'): export(P,OUT+'/ops.json')
  tr=np.fromfile(f"{D}/{tag}.bin",dtype=np.int32).reshape(-1,5); stt=np.searchsorted(tr[:,0],np.arange(len(P['blocks'])+1)); H={}
  for b,(nm,ir,rp) in enumerate(P['blocks']):
    if ':' in nm: t=tr[stt[b]:stt[b+1]]; m=len(rp); base,q=nm.split(':'); H.setdefault((base,ir),{})[q]=fullm(sp.csr_matrix((t[:,4].astype(float),(t[:,1].astype(np.int64)*m+t[:,2],t[:,3])),shape=(m*m,len(P['mons']))),m); H[base,ir]['m']=m
  del tr; keys=sorted(H); tb=table(1,False); i1=mid(P,())[0]; names=[]
  for nm,ir,r in P['blocks']:
    q=nm.split(':')[1] if ':' in nm else ''
    if q in('','C'): names.append((nm.split(':')[0],ir,'eeb' if q else 'sos'))
  seed=pickle.load(open(OUT+'/seed.pkl','rb')) if os.path.exists(OUT+'/seed.pkl') else {}
  for ce in cells:
    fn=OUT+'/c_%g_%g_%g_%g.npz'%ce
    if os.path.exists(fn): continue
    t0=time.time(); kms.CELL=ce; kms.EEB.clear(); bl0,_,_,var,vec,cs=assembleK(P,0,0.,0.,xs); eeb=list(kms.EEB); Bm0,Bb0=assembleB(P,rel,var,n=0); Bm,Bb=clean(Bm0,Bb0,bl0); R_=[];C_=[];V_=[];const=np.zeros(len(P['mons']))
    for k,e in P['full'].items():
      for a,b in e.items():
        if a==i1: const[k]+=float(b)
        else: R_.append(k);C_.append(var[a]);V_.append(float(b))
    Ex=sp.csr_matrix((V_,(R_,C_)),shape=(len(P['mons']),len(var)))
    def lin(d):
      v=np.zeros(Ex.shape[1]); k0=0.
      for k,w in d.items():
        if not k: k0+=w; continue
        i=mid(P,k); v+=w*i[1]*np.asarray(Ex[i[0]].todense()).ravel(); k0+=w*i[1]*const[i[0]]
      return v,k0
    hop=lin({(C(0,(0,0)),A(0,(1,0))):4.}); L=lin(tb['Lxx'][0]); M=lin(tb['Mxx'][0,0]); ob=[(hop,2.),(L,4*al),(M,2*al*al)]; c=-sum(f*v[0] for v,f in ob); c0=-sum(f*v[1] for v,f in ob)
    def tblock(rec):
      (base,ir),x0,Z=rec; h=H[base,ir]; m=h['m']; O=cblock(h,m,ce,1 if base[0]=='a' else -1,Z,x0); dg=np.array(abs(O[np.arange(m)*(m+1)]).sum(1)).ravel(); s=1/np.sqrt(np.maximum(dg,1e-9)); sc=np.outer(s,s).ravel(); O=sp.diags(sc)@O; return ['mt',ir,m,(O@Ex).tocsr(),O@const,s]
    recs=list(seed.get('recs',[])); ext=[tblock(q) for q in recs]; r=None; lin_=lambda v,z:v[0]@z+v[1]
    for rd in range(rounds+1):
      bl=bl0+ext; kw={}
      if r is not None: kw=dict(X=np.concatenate([r['X'],np.zeros(sum(b[2]*(b[2]+1)//2 for b in bl)-len(r['X']))]),z=r['z'],S='z',sig=r['sig'])
      elif seed.get('z') is not None and len(seed['z'])==len(var) and seed['shape']==[b[2] for b in bl]: kw=dict(X=seed['X'],z=seed['z'],S='z',sig=seed['sig'])
      last=rd==rounds; r=admm(bl,c,c0,iters=iters*(2 if last else 1),verbose=10**6,relax=1.7,tol=2e-6,B=Bm,Bb=Bb,**kw); z=r['z']; val=Ex@z+const
      print('RESULT cell',ce,'a',a4,'round',rd,'blocks',len(bl),'kappa %.4f/%.4f'%(-r['primal'],-r['dual']),'K %.4f L %.3f M %.2f n %.4f D %.4f'%(2*lin_(hop,z),2*lin_(L,z),2*lin_(M,z),2*val[mid(P,((0,0,0,0),(1,0,0,0)))[0]],vec[1]@z+cs[1]),'it',r['it'],'t %.0f'%(time.time()-t0),flush=True)
      if last: break
      new=[]
      for base,ir in keys:
        h=H[base,ir]; m=h['m']; G_,R=[(h[q]@val).reshape(m,m) for q in 'GR']; e=2e-4*np.trace(G_+R)/m
        for x0 in X0: new.append(((base,ir),x0,tang(G_+e*np.eye(m),R+e*np.eye(m),x0,0)))
      recs+=new; ext+=[tblock(q) for q in new]
    for q,k in((3.,150),(3.,150),(3.,300)): r=admm(bl,c,c0,iters=k,verbose=10**6,adapt=10**9,relax=1.7,tol=1e-9,X=r['X'],z=r['z'],S='z',sig=r['sig']/q,B=Bm,Bb=Bb)
    X,off=r['X'],r['off']; Ap=sp.vstack([sp.diags(np.where(np.equal(*np.triu_indices(b[2])),1.,np.sqrt(2.)))@b[3][np.triu_indices(b[2])[0]*b[2]+np.triu_indices(b[2])[1]] for b in bl]).tocsr(); Xp=[];arr={};ie=0;meta=[]; wt=[]
    for q,(nm,ir,m,_,_,s) in enumerate(bl):
      ii,jj=np.triu_indices(m); w2=np.where(ii==jj,1.,np.sqrt(2.)); v=X[off[q]:off[q+1]]/w2; Y=np.zeros((m,m)); Y[ii,jj]=v; Y[jj,ii]=v; e,Q=np.linalg.eigh(Y); e=np.maximum(e,0); fac=1.; x4=0; Z=None
      if nm=='eeb': base,_,x,aG,aR,fac=eeb[ie]; ie+=1; b=names.index((base,ir,'eeb')); x4=int(round(4*x))
      elif nm=='mt': (base,_),x0,Z=recs[q-len(bl0)]; b=names.index((base,ir,'eeb')); x4=int(round(4*x0))
      else: b=names.index((nm,ir,'sos'))
      k=e>1e-9*max(1e-3,e.max()); Xp.append(((Q[:,k]*e[k])@Q[:,k].T)[ii,jj]*w2); wt.append(e.sum())
      if not k.sum(): continue
      F0=(Q[:,k]*np.sqrt(e[k]*fac)).T*s
      if nm!='mt' and k.sum()>.6*m: F0=np.linalg.qr(F0,mode='r')
      Fj=np.stack([F0]+([F0@np.where(abs(z_)<1e-10,0,z_).T for z_ in Z] if Z is not None else []),axis=1)
      arr[f'R{len(meta)}']=np.rint(Fj*2.**SH).astype(np.int64); meta.append([b,x4])
    r0=c-Ap.T@np.concatenate(Xp); l0=np.linalg.lstsq(Bm0.T.toarray(),r0,rcond=1e-10)[0]; res=r0-Bm0.T@l0; du=c0-np.concatenate(Xp)@np.concatenate([b[4][np.triu_indices(b[2])[0]*b[2]+np.triu_indices(b[2])[1]]*np.where(np.equal(*np.triu_indices(b[2])),1.,np.sqrt(2.)) for b in bl])+l0@Bb0
    np.savez_compressed(fn,cell=np.array(ce),a=np.array(a4,dtype=np.int64),blocks=np.array(meta,dtype=np.int64),lam=np.rint(l0*2.**SH).astype(np.int64),**arr)
    nt=len(recs); w_=wt[len(bl0):]; keep=sorted(sorted(range(nt),key=lambda i:-w_[i])[:3*len(keys)*2]) if nt else []; seed=dict(recs=[recs[i] for i in keep]); pickle.dump(seed,open(OUT+'/seed.pkl','wb'))
    print('CELL',ce,'need %.4f'%(16*ce[0]/math.pi),'dual %.5f |r|_1 %.5f estimate %.5f'%(-du,abs(res).sum(),-du+abs(res).sum()),'size %.1f MB'%(os.path.getsize(fn)/1e6),'t %.0f'%(time.time()-t0),flush=True)
if __name__=='__main__': main()
