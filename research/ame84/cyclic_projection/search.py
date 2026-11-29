import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,itertools,json,time
from pathlib import Path
root=Path(__file__).parent;rng=np.random.default_rng(20261201)
perms=[]
for a in itertools.combinations(range(8),4):
 if 0 not in a:continue
 p=a+tuple(i for i in range(8) if i not in a);perms.append((p,np.argsort(p)))
def evaluate(v):
 out=[]
 for p,_ in perms:
  m=v.transpose(p).reshape(256,256);rho=m@m.conj().T
  out.append(float(np.vdot(rho,rho).real))
 return 256*float(np.mean(out))-1
v=rng.normal(size=(4,)*8)+1j*rng.normal(size=(4,)*8);v/=np.linalg.norm(v)
best=evaluate(v);history=[];t=time.monotonic()
# Bounded pilot of user's sequential overrelaxed projections; NOT product-space DR.
for sweep in range(1,41):
 alpha=1.25 if sweep<28 else 1.0
 for k in rng.permutation(35):
  p,inv=perms[k];u,s,vh=np.linalg.svd(v.transpose(p).reshape(256,256),full_matrices=False)
  target=(u@vh/16).reshape((4,)*8).transpose(inv)
  v+=alpha*(target-v);v/=np.linalg.norm(v)
 if sweep%5==0:
  loss=evaluate(v);history.append(dict(sweep=sweep,alpha=alpha,loss=loss))
  if loss<best:best=loss;np.save(root/'best.npy',v)
  print(sweep,loss,best,flush=True)
np.save(root/'final.npy',v)
w=np.load(root/'best.npy');pur=[];err=[]
for p,_ in perms:
 eig=np.linalg.svd(w.transpose(p).reshape(256,256),compute_uv=False)**2
 pur.append(float(eig@eig));err.append(float(np.max(np.abs(eig-1/256))))
result=dict(method='Sequential overrelaxed alternating projections, not Douglas-Rachford',seed=20261201,restarts=1,sweeps=40,projections=1400,seconds=time.monotonic()-t,best_loss=best,independent_svd_loss=256*float(np.mean(pur))-1,max_eigenvalue_error=max(err),history=history,proof=False)
(root/'result.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result),flush=True)
