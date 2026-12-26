from t3 import *
import itertools
def msites(k,s): # k-tuples with spread<=s containing... canonical up to translation: first site of median at origin -> all tuples in ball(s) with spread<=s, translation-reduced
  B=ball(s); out={}
  for t in itertools.product(B,repeat=k):
    if spread(t)<=s:
      a=min(p[0] for p in t);b=min(p[1] for p in t); key=tuple((p[0]-a,p[1]-b) for p in t); out.setdefault(key,t)
  return list(out)
def shifted(k,s,ro):  # all translates with every site inside the ball ro (l1)
  T=[]
  for t in msites(k,s):
    for w in ball(ro+2*s):
      u=tuple((p[0]+w[0],p[1]+w[1]) for p in t)
      if max(n1(p) for p in u)<=ro: T.append(u)
  return sorted(set(T))
def comp(spec,R1=6,R2=3):
  """spec: dict family->[(spread,offset ball)], union"""
  S=fam(R1,0,R2)
  def add(names,f,k):
    pass
  F3={'Ec':(Ec,3,'a1/2'),'EEc':(EEc,5,'a1/2'),'quart':(quart,3,'a3/2'),'ED0':(ED0,4,'p0'),'ED1':(ED1,4,'p1'),'EE':(EE,4,'n0'),'TE':(TE,4,'n1'),'ccc':(ccc,3,'m3')}
  cj={'a1/2':'c1/2','a3/2':'c3/2','p0':'q0','p1':'q1','m3':'p3'}; cnt={}
  for nm,l in spec.items():
    f,k,sec=F3[nm]; T=set()
    for s,ro in l: T|=set(shifted(k,s,ro))
    x=[f(*t) for t in sorted(T)]; cnt[nm]=len(x); S.setdefault(sec,[]); S[sec]+=x
    if sec in cj: S.setdefault(cj[sec],[]); S[cj[sec]]+=[conj(p) for p in x]
  print('counts',cnt,flush=True); return S
if __name__=='__main__':
  name=sys.argv[1]; spec=eval(sys.argv[2]); it=int(sys.argv[3]); kw=eval(sys.argv[4]) if len(sys.argv)>4 else {}
  run(name,comp(spec,**kw),it,gpu=False)
