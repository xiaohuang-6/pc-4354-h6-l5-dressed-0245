"""big.py CONF CERTDIR FILE a4096 "ic:T,mu,h;..." iters [VAL.pkl]
takes the energy-entropy vectors of a released certificate file (h=0, integer arrays) for both spins and completes the identity at (T,mu,h).
ic: corner of the file whose squares start the iteration (same T and mu, h=0).  VAL.pkl: moments of the solved centre (val0.py) as start.  Floating point."""
from pmodel import *
class BigCorners(Corners):
  def cert(C,DIR,fn):
    M=C.M; z=np.load(DIR+'/'+fn); ops=json.load(open(DIR+'/ops.json'))['blocks']; C.names=[(b['name'],b['irrep'],b['kind']) for b in ops]
    mine={(nm,ir,'eeb'):r for nm,ir,r in M.P['blocks'] if nm.endswith(':C') for nm in [nm[:-2]]}; 
    for b in ops:
      if b['kind']=='eeb': r=mine[b['name'],b['irrep'],'eeb']; assert [[[int(c),[list(map(int,o)) for o in m]] for c,m in p] for p in r]==b['ops'],'operators differ'
    C.Fs=[]; C.zc=z
    for q,(b,x4) in enumerate(z['eblocks']):
      nm,ir,_=C.names[b]; Fj=np.rint(z[f'E{q}']/math.sqrt(2))/2.**SH      # integers again, as they will stand in the file
      for s in ('|u','|d'): C.Fs.append(((nm+s,ir),x4/4.,Fj))
  def startX(C,ic):
    """squares of corner ic, half for each spin (one third for triplets)"""
    M=C.M; z=C.zc; pos={}; X=[np.zeros(b[2]*(b[2]+1)//2) for b in C.sos]
    for i,(nm,ir) in enumerate(M.sosname): pos[nm,ir,'sos']=i
    for i,k in enumerate(M.keys): pos[k[0],k[1],'eeb']=len(M.SOS)+i
    for q,b in enumerate(z[f'blocks{ic}']):
      nm,ir,kind=C.names[b]; R=z[f'R{ic}_{q}'][:,0]/2.**SH; tg=[(nm,1.)] if nm in SPIN0 else [(nm+s,1/3 if nm in('n1','p1','q1') else .5) for s in ('|u','|d')]
      for t,w in tg: i=pos[t,ir,kind]; m=C.sos[i][2]; ii,jj,wt,_=tri(m); Y=R/C.sos[i][5]; X[i]=(Y.T@Y)[ii,jj]*wt*w
    C.X=np.concatenate(X)
def zstart(M,fn):
  d=pickle.load(open(fn,'rb')); v=d['val']; ix=d['ix']; z=np.zeros(len(M.var)); miss=0
  for k,i in M.var.items():
    if k[0]!='e': continue
    m=M.P['mons'][k[1]]; best=None
    for f in (0,1):
      c,s=canon_py([(o[0],o[1]^f,o[2],o[3]) for o in m])
      if c in ix: best=s*v[ix[c]]; break
    if best is None: miss+=1
    else: z[i]=best
  print('start moments missing',miss,flush=True); return z
def main():
  cf=json.load(open(sys.argv[1])); t0=time.time(); M=PModel(cf,int(sys.argv[4])/4096); C=BigCorners(M); C.cert(sys.argv[2],sys.argv[3]); print('ready t %.0f'%(time.time()-t0),flush=True); z0=zstart(M,sys.argv[7]) if len(sys.argv)>7 else np.zeros(len(M.var)); last=None
  for c in sys.argv[5].split(';'):
    ic,c=c.split(':'); T,mu,h=map(float,c.split(','))
    if ic!=last: C.startX(int(ic)); C.z=z0[C.use]; C.sig=float(os.environ.get('SIG','1')); C.l0=C.pinvB@(M.cQ-M.Ex.T@C.vE(T,mu,0.)-C.At(C.X)); last=ic
    p,du,r=C.run(T,mu,h,int(sys.argv[6])); import resource; print('CORNER %s T %g mu %g h %g need %.4f primal/dual %.5f/%.5f rest %.4f estimate %.5f sig %.2g t %.0f peak %d MB'%(sys.argv[3],T,mu,h,16*T/math.pi,p,du,r,du+r,C.sig,time.time()-t0,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024),flush=True)
if __name__=='__main__': main()
