from geometry import source, words
import numpy as np
import json,sys
from pathlib import Path
from scipy.optimize import minimize
from itertools import combinations
out=Path(sys.argv[2])
g=np.load(out/'quadratic-signs.npy')
axes=list(combinations(range(8),4))
order=np.ravel_multi_index(words.T,(4,)*8)
tensor=np.zeros(4**8,dtype=np.int32)
tensor[order]=g
tensor=tensor.reshape((4,)*8)
def flatten(t,a):
    b=tuple(i for i in range(8) if i not in a)
    return t.transpose(a+b).reshape(256,256)
checks=[]
for a in axes:
    mat=flatten(tensor,a)
    gram=mat@mat.T
    ok=np.array_equal(gram,4*np.eye(256,dtype=int))
    numerator=int(np.sum(gram.astype('int64')**2))
    checks.append(dict(cut=[i+1 for i in a],passes=ok,purity_numerator=numerator,purity_denominator=1024**2))
json.dump(checks,open(out/'direct-marginals.json','w'))
assert len([c for c in checks if c['passes']])==68
lookup={tuple(row):i for i,row in enumerate(words)}
reorder=np.array([lookup[tuple(row)] for row in np.load(source/'support.npy')])
idx=reorder[np.array([c['phase_blocks'] for c in json.load(open(source/'result.json'))['cuts']])].reshape(-1,4,4)
def evaluate(theta):
    z=np.exp(1j*theta)[idx]
    residual=z@z.conj().transpose(0,2,1)-4*np.eye(4)
    loss=np.vdot(residual,residual).real/(4096*35)
    grad=4*(z.conj()*(residual@z)).imag/(4096*35)
    return loss,np.bincount(idx.ravel(),weights=grad.ravel(),minlength=1024)
base=np.pi*(1-g)/2
base_loss=evaluate(base)[0]
assert abs(base_loss-3/35)<1e-13
rng=np.random.default_rng(38401)
start=rng.uniform(-np.pi,np.pi,1024)
h=rng.normal(size=1024);eps=2e-6
assert abs((evaluate(start+eps*h)[0]-evaluate(start-eps*h)[0])/(2*eps)-h@evaluate(start)[1])<1e-8
best=base_loss; history=[]
for i,width in enumerate([.09,.35,.8,None,None,None]):
    start=rng.uniform(-np.pi,np.pi,1024) if width is None else base+width*rng.normal(size=1024)
    opt=minimize(evaluate,start,jac=True,method='L-BFGS-B',options={'maxiter':280,'ftol':1e-14,'gtol':1e-9})
    history.append(dict(seed_index=i,width=width,loss=float(opt.fun),iterations=int(opt.nit)))
    if opt.fun<best-1e-10:
        best=float(opt.fun)
        np.save(out/'continuous-best.npy',opt.x)
    print(history[-1],flush=True)
(out/'continuous.json').write_text(json.dumps(history,indent=2))
