from t2 import *
def spread(t): 
  xs=sorted(p[0] for p in t); ys=sorted(p[1] for p in t); m=len(t)//2; return sum(abs(x-xs[m]) for x in xs)+sum(abs(y-ys[m]) for y in ys)
def setS(sel,Rb,R1=6,R2=3,m5=0):
  S=fam(R1,0,R2); B=ball(Rb); d=[Ec(x,y,z) for x in B for y in B for z in B if sel(x,y,z) and (x,y,z)!=((0,0),)*3]
  if m5: d+=[EEc(*t) for t in tup(5,m5)]
  S['a1/2']+=d; S['c1/2']+=[conj(p) for p in d]; print('Ec count',len(d)); return S
if __name__=='__main__':
  w=sys.argv[1]; it=int(sys.argv[2])
  sels={'A':(lambda x,y,z:(lambda s:s<=2 and max(n1(x),n1(y),n1(z))<=[5,4,3][s])(spread((x,y,z))),5),'A3':(lambda x,y,z:(lambda s:s<=3 and max(n1(x),n1(y),n1(z))<=[5,4,3,2][s])(spread((x,y,z))),5),
   'sp1c':(lambda x,y,z:spread((x,y,z))<=1,4),'S4':(lambda x,y,z:n1(x)+n1(y)+n1(z)<=4,4),
   'sp1':(lambda x,y,z:spread((x,y,z))<=1,2),'sp1b':(lambda x,y,z:spread((x,y,z))<=1,3),
   'sp2':(lambda x,y,z:spread((x,y,z))<=2,2),'sp2o':(lambda x,y,z:spread((x,y,z))<=2 and max(n1(x),n1(y),n1(z))<=2 and min(n1(x),n1(y),n1(z))<=1,2),
   'mx4':(lambda x,y,z:max(n1(x),n1(y),n1(z))<=2 and n1(x)+n1(y)+n1(z)<=4,2),'S3':(lambda x,y,z:n1(x)+n1(y)+n1(z)<=3,3),
   'z0':(lambda x,y,z:n1(z)<=1 and n1(x)<=2 and n1(y)<=2 and spread((x,y))<=1,2),
   'S5':(lambda x,y,z:n1(x)+n1(y)+n1(z)<=5,5)}
  s,R=sels[w]; run(w,setS(s,R),it,gpu=len(sys.argv)>3)
