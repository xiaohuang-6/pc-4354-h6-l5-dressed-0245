"""wcert.py: writes integer certificates f_*.npz and ops.json for chk/check_field.py from a BigCorners object.
usage: wcert.py CONF CERTDIR FILE a4096 OUTDIR NAME "mu_u,mu_d;.." "directions" iters [VAL.pkl]      the vertices are (m1+H,m1-H);(m2+H,m2-H) for a released cell [m1,m2], or one vertex for the half-infinite cell"""
from big import *
def write_ops(M,out):
  bl=[]; C=M.P
  for nm,ir,r in C['blocks']:
    if nm.endswith((':G',':R')): continue
    bl.append(dict(kind='eeb' if nm.endswith(':C') else 'sos',name=nm.split(':')[0],H=[[int(g),int(c)] for g,c in IR[ir]],irrep=ir,ops=[[[int(c),[list(map(int,o)) for o in m]] for c,m in p] for p in r]))
  st=[tuple(tuple(map(int,o)) for o in m) for m in C['relmon']]; M.stat=list(dict.fromkeys(st+[tuple((o[0],1-o[1],o[2],o[3]) for o in m) for m in st])); M.bidx={(b['name'],b['irrep'],b['kind']):i for i,b in enumerate(bl)}
  _tmp=out+'/ops.json.tmp.%d'%os.getpid()
  with open(_tmp,'w') as _f: json.dump(dict(U=8,blocks=bl,stationary=[[list(o) for o in m] for m in M.stat]),_f)
  os.replace(_tmp,out+'/ops.json')
class Writer(BigCorners):
  def open(C,out,a4,strip,verts,dirs):
    os.makedirs(out,exist_ok=True); write_ops(C.M,out); meta=[]; C.arr=dict(strip=np.array(strip),a=np.array(a4,dtype=np.int64),vertices=np.rint(np.array(verts)*1000).astype(np.int64).reshape(-1,2),unbounded=np.array(dirs,dtype=np.int64))
    for q,(k,x,F_) in enumerate(C.Fs): I_=np.rint(F_*2.**SH).astype(np.int64); assert abs(I_/2.**SH-F_).max()<1e-15; C.arr[f'E{q}']=I_; meta.append([C.M.bidx[k[0][:-2],k[1],'eeb'],int(round(4*x)),'ud'.index(k[0][-1])])
    C.arr['eblocks']=np.array(meta,dtype=np.int64).reshape(-1,3)
  def store(C,c,T,mu,h):
    """squares and multipliers of the last run; returns the estimate of kappa for the rounded data"""
    M=C.M; v=C.vE(T,mu,h); cc=M.cQ-M.Ex.T@v; cc0=M.cQ0-v@M.const; off=C.Q.off(); mt=[]; Xp=[]
    for i,b in enumerate(C.sos):
      m=b[2]; ii,jj,w,_=tri(m); Y=np.zeros((m,m)); y=C.X[off[i]:off[i+1]]/w; Y[ii,jj]=y; Y[jj,ii]=y; e,Q=np.linalg.eigh(Y); k=e>1e-10*max(1e-3,e.max()); e=e[k];Q=Q[:,k]; Xp.append(((Q*e)@Q.T)[ii,jj]*w)
      if not len(e): continue
      nm,ir=M.sosname[i] if i<len(M.SOS) else M.keys[i-len(M.SOS)]; kind='sos' if i<len(M.SOS) else 'eeb'; s='ud'.index(nm[-1]) if '|' in nm else 0; base=nm.split('|')[0]; F0=(Q*np.sqrt(e)).T*b[5]*(.5 if base in('n1','p1','q1') else 1.)
      F0=np.linalg.qr(F0,mode='r') if len(e)>.6*m else F0; C.arr[f'R{c}_{len(mt)}']=np.rint(F0[:,None,:]*2.**SH).astype(np.int64); mt.append([M.bidx[base,ir,kind],s])
    X=np.concatenate(Xp); r0=cc-C.At(X); lm=C.pinvB@r0; res=r0-M.B.T@lm; du=cc0-X@np.concatenate([b[4][tri(b[2])[3]]*tri(b[2])[2] for b in C.sos])+lm@M.b; lr=M.lamT@lm; pos={m:i for i,m in enumerate(M.stat)}; L=np.zeros(len(M.stat)); st=M.P['relmon']
    for (kr,o),x in zip(M.rowmap,lr): m=tuple(tuple(map(int,q)) for q in st[kr]); f=tuple((q[0],1-q[1],q[2],q[3]) for q in m); L[pos[m]]+=x/2; L[pos[f]]+=x/2*(-1 if o else 1)
    C.arr[f'blocks{c}']=np.array(mt,dtype=np.int64).reshape(-1,2); C.arr[f'lam{c}']=np.rint(L*2.**SH).astype(np.int64); return -du,abs(res).sum()
  def close(C,fn): np.savez_compressed(fn,**C.arr); print('wrote',os.path.basename(fn),'%.1f MB'%(os.path.getsize(fn)/1e6),flush=True)
def main():
  cf=json.load(open(sys.argv[1])); t0=time.time(); a4=int(sys.argv[4]); M=PModel(cf,a4/4096); C=Writer(M); C.cert(sys.argv[2],sys.argv[3]); z0=zstart(M,sys.argv[10]) if len(sys.argv)>10 else np.zeros(len(M.var))
  V=[tuple(map(float,v.split(','))) for v in sys.argv[7].split(';')]; D_=[int(x) for x in sys.argv[8].split(',') if x]; Ts=(float(os.environ.get('T1','.25')),float(os.environ.get('T2','.319'))); C.open(sys.argv[5],a4,Ts,V,D_); worst=9
  low=C.zc['blocks0'].shape and 'blocks2' not in C.zc.files
  for it,T in enumerate(Ts):
    for iv,(u,d) in enumerate(V):
      m0,h=(u+d)/2,(u-d)/2; C.startX(it if low else 2*it+iv); C.z=z0[C.use]; C.sig=1.; C.l0=C.pinvB@(M.cQ-M.Ex.T@C.vE(T,m0,0.)-C.At(C.X))      # start: squares of the released corner at the same (T,m), h = 0
      p,du,r=C.run(T,m0,h,int(sys.argv[9])); k,r=C.store(2*iv+it,T,m0,h); m=16*T/math.pi-k-5/3*r; worst=min(worst,m); print('VERTEX %s T %g (%g,%g) primal/dual %.5f/%.5f bound %.5f + 5/3*%.5f margin %.5f t %.0f'%(sys.argv[6],T,u,d,p,du,k,r,m,time.time()-t0),flush=True)
  C.close(sys.argv[5]+'/f_'+sys.argv[6]+'.npz'); print('worst margin %.5f'%worst)
if __name__=='__main__': main()
