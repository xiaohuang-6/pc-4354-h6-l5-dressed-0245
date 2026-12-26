"""quad.py CONF a4096 OUTDIR NAME "mu_u,mu_d" rounds iters citers     certificate for the quadrant mu_u >= u, mu_d <= d: only raising operators for spin up, only lowering
operators for spin down.  One search at T1, then the identity at (T1,u,d) and (T2,u,d) with the same vectors.  Writes f_NAME.npz for chk/check_field.py."""
from wcert import *
def main():
  cf=json.load(open(sys.argv[1])); t0=time.time(); a4=int(sys.argv[2]); M=PModel(cf,a4/4096); u,d=map(float,sys.argv[5].split(',')); rounds,iters,ci=map(int,sys.argv[6:9]); T1,T2=float(os.environ.get('T1','.25')),float(os.environ.get('T2','.319'))
  keys=[k for k in M.keys if (k[0][0],k[0][-1]) in (('c','u'),('a','d'))]; mu,h=(u+d)/2,(u-d)/2; r,recs,pr,dims=solve_point(M,cf,T1,mu,h,rounds,iters,keys=keys)
  C=Writer(M); C.load(recs,r['X'],r['off'],dims,[M.eblock(q,T1,mu,h)[5] for q in recs]); C.Fs=[(k,x,np.rint(F_*2.**SH)/2.**SH) for k,x,F_ in C.Fs]; print('vectors',len(C.Fs),{s:sum(1 for k,_,_ in C.Fs if k[0][-1]==s) for s in 'ud'},flush=True)
  C.open(sys.argv[3],a4,(T1,T2),[(u,d)],[1,2]); C.start(T1,mu,h,r['X'],r['z'],r['sig']); worst=9
  for it,T in enumerate((T1,T2)):
    p,du,_=C.run(T,mu,h,ci); k,rs=C.store(it,T,mu,h); m=16*T/math.pi-k-5/3*rs; worst=min(worst,m); print('VERTEX %s T %g (%g,%g) primal/dual %.5f/%.5f bound %.5f + 5/3*%.5f margin %.5f t %.0f'%(sys.argv[4],T,u,d,p,du,k,rs,m,time.time()-t0),flush=True)
  C.close(sys.argv[3]+'/f_'+sys.argv[4]+'.npz')
if __name__=='__main__': main()
