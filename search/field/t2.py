from t1 import *
def tup(k,R): 
  out=[]
  def rec(t,r):
    if len(t)==k: out.append(tuple(t)); return
    for p in ball(r): rec(t+[p],r-n1(p))
  rec([],R); return out
def base(R1=4,R3=3,R2=3): return fam(R1,R3,R2)
def run(name,S,it=1500,**k):
  P=make(S,name,verbose=False); B=assemble(P); r=admm(*B[:3],iters=it,verbose=200,**k); print(name,'max block',max(b[2] for b in B[0]),'moments',len(B[1]),f"primal {r['primal']:.5f} dual {r['dual']:.5f} lb {r['lb']:.5f} it {r['it']} t {r['t']:.0f}",flush=True); return P,B,r
if __name__=='__main__':
  w=sys.argv[1]
  if w=='base': run('b433',base())
  if w=='R2': run('b434',base(4,3,4))
  if w=='R1': run('b633',base(6,3,3))
  if w=='EE':
    for R in (1,2):
      S=base(); S['n0']+=[EE(*t) for t in tup(4,R)]; run(f'EE{R}',S)
  if w=='TE':
    for R in (1,2):
      S=base(); S['n1']+=[TE(*t) for t in tup(4,R)]; run(f'TE{R}',S)
  if w=='ED':
    for R in (1,2):
      S=base(); 
      for a,b,f in(('p0','q0',ED0),('p1','q1',ED1)): x=[f(*t) for t in tup(4,R)]; S[a]+=x; S[b]+=[conj(p) for p in x]
      run(f'ED{R}',S)
  if w=='EEc':
    for R in (1,2):
      S=base(); x=[EEc(*t) for t in tup(5,R)]; S['a1/2']+=x; S['c1/2']+=[conj(p) for p in x]; run(f'EEc{R}',S)
  if w=='ccc':
    x=[ccc(*t) for t in tup(3,3)]; S=base(); S['m3']=x; S['p3']=[conj(p) for p in x]; run('ccc3',S)
