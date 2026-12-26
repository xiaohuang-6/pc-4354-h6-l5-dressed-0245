from t4 import *
NB=[(1,0),(-1,0),(0,1),(0,-1)]
def norder(m,c,out):
  for i in range(len(m)-1):
    if m[i][0]==1 and m[i+1][0]==0:
      if m[i][1:]==m[i+1][1:]: norder(m[:i]+m[i+2:],c,out)
      norder(m[:i]+(m[i+1],m[i])+m[i+2:],-c,out); return
  l=list(m); s=1
  for i in range(1,len(l)):
    j=i
    while j>0 and key(l[j])<key(l[j-1]): l[j],l[j-1]=l[j-1],l[j]; s=-s; j-=1
  if any(l[i]==l[i-1] for i in range(1,len(l))): return
  out[tuple(l)]=out.get(tuple(l),0)+c*s
def commH(m,U=8):
  """[H,m] for a normal ordered monomial, only terms of H touching it"""
  out={}; S={o[2:] for o in m}
  for s in(0,1):
    for x in S:
      for d in NB:
        y=(x[0]+d[0],x[1]+d[1])
        for a,b in((x,y),(y,x)) if y not in S else ((x,y),):
          h=((0,s,*a),(1,s,*b)); norder(h+m,-1,out); norder(m+h,1,out)
  for x in S:
    h=((0,0,*x),(1,0,*x),(0,1,*x),(1,1,*x)); norder(h+m,U,out); norder(m+h,-U,out)
  return {k:v for k,v in out.items() if v}
def relations(P,maxlen=4,U=8,maxspread=99):
  mid(P,()); cache={}; R=[]; n0=0; P['relmon']=[]
  def cid(m):
    if m not in cache:
      try: cache[m]=mid(P,m)
      except KeyError: cache[m]=None
    return cache[m]
  for k,m in enumerate(P['mons']):
    if len(m)>maxlen or len(m)<2 or spread([o[2:] for o in m])>maxspread: continue
    r={}; ok=True
    for q,v in commH(m,U).items():
      i=cid(q)
      if i is None: ok=False; break
      r[i[0]]=r.get(i[0],0)+v*i[1]
    if not ok: n0+=1; continue
    r={a:b for a,b in r.items() if b}
    if r: R.append(r); P['relmon'].append(m)
  print('stationarity relations',len(R),'skipped (outside the moment set)',n0,flush=True); return R
