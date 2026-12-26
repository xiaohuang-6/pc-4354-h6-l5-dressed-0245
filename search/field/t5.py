from comm import *
def assembleB(P,rels,var,U=8.,n=7/8):
  i1=mid(P,())[0]; ro=mid(P,((0,0,0,0),(1,0,0,0)))[0]; fixed={i1:1.,ro:n/2} if n else {i1:1.}; R=[];Cc=[];V=[];b=[]
  for r in rels:
    e={};c=0.
    for k,v in r.items():
      for a,w in P['full'][k].items():
        if a in fixed: c+=v*float(w)*fixed[a]
        else: e[var[a]]=e.get(var[a],0)+v*float(w)
    e={a:v for a,v in e.items() if abs(v)>1e-12}
    if e: 
      i=len(b); b.append(-c)
      for a,v in e.items(): R.append(i);Cc.append(a);V.append(v)
    elif abs(c)>1e-12: print('inconsistent',r)
  return sp.csr_matrix((V,(R,Cc)),shape=(len(b),len(var))),np.array(b)
if __name__=='__main__':
  P=make(comp(eval(sys.argv[2])),sys.argv[1],verbose=False); bl,c,c0,var=assemble(P); rel=relations(P,4); Bm,Bb=assembleB(P,rel,var); print('rows',Bm.shape,flush=True)
  import gc; gc.collect(); r=admm(bl,c,c0,iters=int(sys.argv[3]),B=Bm,Bb=Bb,verbose=100,tmax=float(sys.argv[4]) if len(sys.argv)>4 else 1e9); np.savez(sys.argv[1]+'_X.npz',X=r['X'],z=r['z'],off=r['off']); print({k:v for k,v in r.items() if k in('primal','dual','lb','it','t')})
