import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,json,itertools,time
from pathlib import Path
from scipy.optimize import minimize
root=Path(__file__).parent;rng=np.random.default_rng(20261129)
rows=json.loads((root.parent/'polarization/result.json').read_text())['rows']
x=np.indices([2]*16,dtype=np.int8).reshape(16,-1);phase=np.zeros(65536,dtype=np.int8)
for i in range(16):
 for j in range(i+1,16):
  if rows[i]>>j&1:phase^=x[i]*x[j]
base=(1-2*phase).astype(np.complex128)/256
perms=[]
for s in itertools.combinations(range(8),4):
 if 0 not in s:continue
 a=tuple(j for i in s for j in (2*i,2*i+1));p=a+tuple(j for j in range(16) if j not in a)
 perms.append((p,np.argsort(p)))
count=0;bestloss=1e9;best=base.copy();history=[]
def evaluate(v,grad=False):
 global count,bestloss,best
 norm=np.linalg.norm(v);v=v/norm;st=v.reshape([2]*16);gs=np.zeros_like(st) if grad else None;pur=[]
 for p,inv in perms:
  a=st.transpose(p).reshape(256,256);rho=a@a.conj().T;pur.append(float(np.vdot(rho,rho).real))
  if grad:gs+=(rho@a).reshape([2]*16).transpose(inv)
 loss=256*np.mean(pur)-1;count+=1
 if loss<bestloss:
  bestloss=float(loss);best=v.copy();np.save(root/'best-state.npy',best)
 if grad:
  g=4*256/35*gs.reshape(-1);g=(g-v*np.vdot(v,g).real)/norm
  return loss,g
 return dict(loss=float(loss),mean_purity=float(np.mean(pur)),max_purity=max(pur),purities=pur)
initial=evaluate(base);print('baseline',initial['loss'],flush=True)
# Verify analytic gradient with a directional central difference.
v=base+0.03*(rng.normal(size=65536)+1j*rng.normal(size=65536))/256
f,g=evaluate(v,True);h=rng.normal(size=65536)+1j*rng.normal(size=65536);h/=np.linalg.norm(h);eps=1e-5
fd=(evaluate(v+eps*h)['loss']-evaluate(v-eps*h)['loss'])/(2*eps);an=np.vdot(g,h).real
assert abs(fd-an)<1e-6,(fd,an)
record={'seed':20261129,'baseline':initial,'gradient_check':{'finite_difference':fd,'analytic':float(an)},'spin_trials':[],'nonquadratic_trials':[],'optimizations':[]}
# U(theta)=cos(theta)I-i sin(theta)SWAP, exchange interaction up to global phase.
edges=[(0,2),(0,5),(1,8),(2,10),(4,14),(7,13)]
for i,j in edges:
 swapped=base.reshape([2]*16).swapaxes(i,j).reshape(-1)
 for theta in (np.pi/8,np.pi/4):
  candidate=np.cos(theta)*base-1j*np.sin(theta)*swapped
  m=evaluate(candidate);record['spin_trials'].append({'spins':[i+1,j+1],'theta':float(theta),'loss':m['loss']})
print('exchange trials finished',bestloss,flush=True)
# Genuine three-body diagonal phases, outside quadratic graph phase family.
for triple in [(0,2,4),(1,5,9),(0,7,14),(3,8,15)]:
 mask=np.prod(x[list(triple)],axis=0)
 for theta in (np.pi/2,np.pi):
  m=evaluate(base*np.exp(1j*theta*mask));record['nonquadratic_trials'].append({'spins':[i+1 for i in triple],'theta':float(theta),'loss':m['loss']})
print('nonquadratic trials finished',bestloss,flush=True)
# Full complex amplitudes: no graph restriction. Finite local optimization, not proof.
for label,start,maxiter in [('graph_perturbed',base+0.1*(rng.normal(size=65536)+1j*rng.normal(size=65536))/256,70),('random',rng.normal(size=65536)+1j*rng.normal(size=65536),50)]:
 calls=0
 def fun(z):
  global calls
  vv=z[:65536]+1j*z[65536:];f,g=evaluate(vv,True);calls+=1
  if calls%10==0:print(label,'eval',calls,'loss',float(f),'best',bestloss,flush=True)
  return f,np.concatenate([g.real,g.imag])
 start=start/np.linalg.norm(start)
 opt=minimize(fun,np.concatenate([start.real,start.imag]),jac=True,method='L-BFGS-B',options={'maxiter':maxiter,'maxcor':7,'ftol':1e-13,'gtol':1e-9,'maxls':12})
 record['optimizations'].append({'start':label,'iterations':int(opt.nit),'evaluations':calls,'loss':float(opt.fun),'message':str(opt.message)})
 (root/'progress.json').write_text(json.dumps(record,indent=2))
print('finished',bestloss,flush=True)
record['evaluations']=count;record['best']=evaluate(best);record['solved']=False
record['limitation']='Floating-point local exploration; small residual is not exact existence or a Lean proof. No claim of exhaustive methods.'
(root/'result.json').write_text(json.dumps(record,indent=2))
