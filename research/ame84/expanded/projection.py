import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,itertools,json
from pathlib import Path
root=Path(__file__).parent;rng=np.random.default_rng(20261130)
perms=[]
for s in itertools.combinations(range(8),4):
 if 0 not in s:continue
 a=tuple(j for i in s for j in (2*i,2*i+1));p=a+tuple(j for j in range(16) if j not in a);perms.append((p,np.argsort(p)))
def score(v):
 st=v.reshape([2]*16);ps=[]
 for p,inv in perms:
  m=st.transpose(p).reshape(256,256);rho=m@m.conj().T;ps.append(float(np.vdot(rho,rho).real))
 return 256*np.mean(ps)-1
best=np.load(root/'best-state.npy');bc=float(score(best));history=[]
for label in ('near_best','random'):
 st=best.copy() if label=='near_best' else rng.normal(size=65536)+1j*rng.normal(size=65536)
 if label=='near_best':st+=0.2*(rng.normal(size=65536)+1j*rng.normal(size=65536))/256
 st=st/np.linalg.norm(st);st=st.reshape([2]*16)
 for sweep in range(10):
  for k in rng.permutation(35):
   p,inv=perms[k];m=st.transpose(p).reshape(256,256)
   u,s,vh=np.linalg.svd(m,full_matrices=False)
   target=((u@vh)/16).reshape([2]*16).transpose(inv)
   st=0.8*st+0.2*target;st/=np.linalg.norm(st.reshape(-1))
  c=float(score(st));history.append({'start':label,'sweep':sweep+1,'loss':c});print(label,sweep+1,c,flush=True)
  if c<bc:bc=c;best=st.reshape(-1).copy();np.save(root/'projection-best.npy',best)
(root/'projection-result.json').write_text(json.dumps({'seed':20261130,'projections':700,'best_loss':bc,'history':history,'solved':False,'limitation':'Finite floating-point alternating projections; not a proof.'},indent=2))
