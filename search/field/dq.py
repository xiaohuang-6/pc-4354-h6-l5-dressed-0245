# relaxation test for the dressed operator Q = K_x + 2a[B,J] - a^2[B,[B,H]] (direction average; cross terms between x and y dropped = favourable)
import kms, pickle
from kms import *
def add_(d,p,f=1):
  for c,m in p:
    o={}; norder(tuple(m),1,o)
    for q,v in o.items(): d[q]=d.get(q,0)+f*c*v
  return d
def cann(m):
  a=min(o[2] for o in m); b=min(o[3] for o in m); return tuple((o[0],o[1],o[2]-a,o[3]-b) for o in m)
def dens(b,c):
  """density of [sum of translates of b, sum of translates of c]"""
  sb={o[2:] for _,m in b for o in m}; r={}
  for d in {(q[0]-p[0],q[1]-p[1]) for p in sb for _,m in c for o in m for q in [o[2:]]}:
    for c1_,m1 in b:
      t=tuple((o[0],o[1],o[2]+d[0],o[3]+d[1]) for o in m1); s1={o[2:] for o in t}
      for c2_,m2 in c:
        if s1.isdisjoint({o[2:] for o in m2}): continue
        add_(r,[(1,t+tuple(m2))],c1_*c2_); add_(r,[(1,tuple(m2)+t)],-c1_*c2_)
  out={}
  for q,v in r.items():
    k=cann(q) if q else q; l,s=[],0; o={}; norder(k,1,o)
    for z,w in o.items(): out[z]=out.get(z,0)+v*w
  return {k:v for k,v in out.items() if abs(v)>1e-12}
def ops(e,U=8):
  o=(0,0); H_=lambda i,j,s:[C(s,i),A(s,j)]
  b=[(sg,H_(i,j,s)+[C(1-s,z),A(1-s,z)]) for s in (0,1) for i,j in ((e,o),(o,e)) for sg,z in ((1,e),(-1,o))]
  J=[(sg,H_(i,j,s)) for s in (0,1) for sg,i,j in ((1,o,e),(-1,e,o))]
  bd={}; add_(bd,b); bn=[(v,k) for k,v in bd.items()]
  return bn,J,dens(bn,J),dens(bn,[(v,tuple(k)) for v,k in commp(bn,U=U)])
def objective(P,L,Q2,a):
  """vector over monomials of P; returns coefficient dict and uncovered part"""
  r={};un=[0.,0.,0]; miss=[]
  for d,f in ((L,2*a),(Q2,a*a)):
    for k,v in d.items():
      i=mid(P,k) if k else (0,1)
      if i is None: miss.append((k,v*f)); continue
      r[i[0]]=r.get(i[0],0)+f*v*i[1]
  return r,miss
def swap(d): 
  o={}
  for k,v in d.items(): add_(o,[(v,tuple((t,s_,y,x) for t,s_,x,y in k))])
  return o
def main():
  import argparse; q=argparse.ArgumentParser(); q.add_argument('--set',default='S'); q.add_argument('--n',type=float,default=.75); q.add_argument('--T',type=float,default=.25); q.add_argument('--mu',type=float,default=1.); q.add_argument('--th',default='0,22.5,45'); q.add_argument('--a',default='0,.03,.06'); q.add_argument('--M2',type=float,default=27.7); q.add_argument('--it',type=int,default=700); q.add_argument('--ch',default='1,[(0,1),(1,1)]'); g=q.parse_args()
  b,J,L,M=ops((1,0)); P=make(comp(SETS[g.set]),'dq'+g.set+str(NG),verbose=False,aux=charged(*eval(g.ch)),comm=commp); rel=relations(P,4); xs=[-6,-4,-3,-2,-1,0,1,2,3,4,6]
  O=[(objective(P,A,B,1.),) for A,B in ((L,{}),(swap(L),{}),({},M),({},swap(M)))]; mL=[objective(P,L,{},.5)[0],objective(P,swap(L),{},.5)[0],objective(P,{},M,1.)[0],objective(P,{},swap(M),1.)[0]]
  for th in map(float,g.th.split(',')):
    kms.TH=th; c2=math.cos(math.radians(th))**2; bl,c,c0,var,vec,cs=assembleK(P,g.n,g.T,g.mu,xs); Bm,Bb=assembleB(P,rel,var,n=g.n); Bm,Bb=clean(Bm,Bb,bl)
    full=P['full']; inv={}
    i1=mid(P,())[0]; ro=mid(P,((0,0,0,0),(1,0,0,0)))[0]; fixed={i1:1.,ro:g.n/2}
    def lin(r):
      v=np.zeros(len(var)); k0=0.
      for k,w in r.items():
        for a,z in full[k].items():
          if a in fixed: k0+=w*float(z)*fixed[a]
          else: v[var[a]]+=w*float(z)
      return v,k0
    E=[lin(r) for r in mL]
    for a in map(float,g.a.split(',')):
      v=2*2*a*(c2*E[0][0]+(1-c2)*E[1][0]); k=2*2*a*(c2*E[0][1]+(1-c2)*E[1][1])+a*a*g.M2
      r=admm(bl,c-v,c0-k,iters=g.it,verbose=10**6,relax=1.7,B=Bm,Bb=Bb); z=r['z']
      print('RESULT dressed, M2 fixed to',g.M2,'set',g.set,'n',g.n,'mu',g.mu,'T',g.T,'th',th,'a',a,'| 2Q_th primal %.4f dual %.4f'%(-r['primal'],-r['dual']),'2K_th %.4f D %.4f L %.3f M %.2f'%(-(c@z+c0),vec[1]@z+cs[1],2*(c2*(E[0][0]@z+E[0][1])+(1-c2)*(E[1][0]@z+E[1][1])),2*(c2*(E[2][0]@z+E[2][1])+(1-c2)*(E[3][0]@z+E[3][1]))),'t %.0f'%r['t'],flush=True)
if __name__=='__main__': main()
