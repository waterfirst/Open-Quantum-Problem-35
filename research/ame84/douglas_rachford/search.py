import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
import itertools,json,time
from pathlib import Path
root=Path(__file__).parent
rng=np.random.default_rng(20261130)
perms=[]
for a in itertools.combinations(range(8),4):
 if 0 not in a: continue
 p=a+tuple(i for i in range(8) if i not in a)
 perms.append((p,np.argsort(p)))
def project(v,k):
 p,inv=perms[k]
 m=v.reshape((4,)*8).transpose(p).reshape(256,256)
 u,s,vh=np.linalg.svd(m,full_matrices=False)
 return ((u@vh)/16).reshape((4,)*8).transpose(inv).reshape(-1)
def evaluate(v):
 v=v/np.linalg.norm(v);pur=[]
 for p,inv in perms:
  m=v.reshape((4,)*8).transpose(p).reshape(256,256)
  r=m@m.conj().T;pur.append(float(np.vdot(r,r).real))
 return float(256*np.mean(pur)-1),pur
base=np.load(root.parent/'expanded/best-state.npy');base/=np.linalg.norm(base)
best,pur=evaluate(base);np.save(root/'best.npy',base)
# Check scaled-unitary projection and idempotence on a full-rank sample.
test=rng.normal(size=65536)+1j*rng.normal(size=65536)
y=project(test,7)
assert abs(np.linalg.norm(y)-1)<1e-12
assert np.linalg.norm(project(y,7)-y)<1e-12
p,_=perms[7];m=y.reshape((4,)*8).transpose(p).reshape(256,256)
assert np.linalg.norm(m@m.conj().T-np.eye(256)/256)<1e-12
history=[];started=time.monotonic()
# Product-space DR: A=product of the 35 scaled-unitary sets, B=consensus.
# z_new=z+beta*(P_B(2P_A(z)-z)-P_A(z)). No normalization of lifted iterates.
for label,beta in [('near_best',1.0),('haar',1.0),('haar_relaxed',0.5)]:
 v=rng.normal(size=65536)+1j*rng.normal(size=65536)
 v/=np.linalg.norm(v)
 if label=='near_best':v=base+0.3*v;v/=np.linalg.norm(v)
 z=np.tile(v,(35,1))
 for it in range(1,81):
  pa=np.stack([project(z[k],k) for k in range(35)])
  consensus=np.mean(2*pa-z,axis=0)
  z+=beta*(consensus-pa)
  if it==1 or it%5==0:
   shadow=pa.mean(axis=0);loss,pur=evaluate(shadow)
   rec=dict(start=label,beta=beta,iteration=it,loss=loss,consensus_residual=float(np.linalg.norm(pa-shadow)/np.sqrt(35)))
   history.append(rec)
   if loss<best:
    best=loss;np.save(root/'best.npy',shadow/np.linalg.norm(shadow))
   print(json.dumps(dict(rec,best_loss=best)),flush=True)
   (root/'progress.json').write_text(json.dumps(dict(best_loss=best,history=history),indent=2))
result=dict(seed=20261130,projection_calls=8400+3,best_loss=best,seconds=time.monotonic()-started,history=history,solved=False,limitation='Finite floating-point search; no existence or nonexistence proof.')
(root/'result.json').write_text(json.dumps(result,indent=2))
print('FINISHED',best,flush=True)
