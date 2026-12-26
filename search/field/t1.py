import sys; from solve import *
ball=lambda r:[(x,y) for x in range(-r,r+1) for y in range(-r,r+1) if abs(x)+abs(y)<=r]
n1=lambda p:abs(p[0])+abs(p[1])
def fam(R1,R3,R2,quartet=False,ext=0):
  S={}
  d=[c1(z) for z in ball(R1)]+[Ec(x,y,z) for x in ball(R3) for y in ball(R3) for z in ball(R3) if n1(x)+n1(y)+n1(z)<=R3]
  S['a1/2']=d; S['c1/2']=[conj(p) for p in d]
  if quartet:
    q=[quart(x,y,z) for x in ball(R3) for y in ball(R3) for z in ball(R3) if n1(x)+n1(y)+n1(z)<=R3 and y<z]; S['a3/2']=q; S['c3/2']=[conj(p) for p in q]
  pr=[(x,y) for x in ball(R2) for y in ball(R2) if n1(x)+n1(y)<=R2]
  S['n0']=[one()]+[E1(x,y) for x,y in pr]; S['n1']=[T1(x,y) for x,y in pr]
  S['p0']=[D0(x,y) for x,y in pr if x<=y]; S['p1']=[D1(x,y) for x,y in pr if x<y]; S['q0']=[conj(p) for p in S['p0']]; S['q1']=[conj(p) for p in S['p1']]
  return S
if __name__=='__main__':
  a=list(map(int,sys.argv[1].split(','))); P=make(fam(a[0],a[1],a[2],quartet=len(a)>3 and a[3]>0),'t'+sys.argv[1].replace(',','_')); B=assemble(P); print('assembled',sum(b[3].nnz for b in B[0]),flush=True)
  r=admm(*B[:3],iters=int(sys.argv[2]),gpu=len(sys.argv)>3,verbose=int(sys.argv[2])//8//20*20)
  print(sys.argv[1],{k:v for k,v in r.items() if k in('primal','dual','lb','it','t')})
