"""moments at the solved centres of the released cells (even under spin flip), for the start of big.py.  run inside a copy of the released search folder: val0.py CONF OUT.pkl MID.pkl..."""
import sys,json,os,pickle
from dr import *
from dr3 import more5
cf=json.load(open(sys.argv[1])); tag='v0_%d'%os.getpid(); os.environ['X5']=repr(cf.get('X5',[])); os.environ['L5']='[]'; st=cf['st']
SEC=comp({**SETS[st[0]],**eval(st[1:] or '{}')}); AUX=charged(*eval(cf['CH'])); more5(SEC,AUX); P=make(SEC,tag,verbose=False,aux=AUX,comm=commp); print('moments',len(P['mons']),len(P['free']),flush=True)
i1=mid(P,())[0]; free=[k for k in P['free'] if k!=i1]; var={k:i for i,k in enumerate(free)}; ix={m:i for i,m in enumerate(P['mons'])}
for x in ('in','bin','rel','mon'):
  if os.path.exists(f'{D}/{tag}.{x}'): os.remove(f'{D}/{tag}.{x}')
for fn in sys.argv[3:]:
  z=pickle.load(open(fn,'rb'))['z']; assert len(z)==len(free),(len(z),len(free)); val=np.array([sum(float(b)*(1. if a==i1 else z[var[a]]) for a,b in P['full'][k].items()) for k in range(len(P['mons']))]); pickle.dump(dict(ix=ix,val=val),open(sys.argv[2]+'/val_'+os.path.basename(fn)[4:],'wb')); print(fn,flush=True)
