import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import numpy as np,itertools,json
root=Path(__file__).parent
v=np.load(root/'best.npy');norm=float(np.linalg.norm(v));v=v/norm
cuts=[]
for a in itertools.combinations(range(8),4):
 if 0 not in a:continue
 p=a+tuple(i for i in range(8) if i not in a)
 m=v.reshape((4,)*8).transpose(p).reshape(256,256)
 lam=np.linalg.svd(m,compute_uv=False)**2
 cuts.append(dict(parties=[i+1 for i in a],purity=float(lam@lam),max_eigenvalue_error=float(np.max(np.abs(lam-1/256)))))
result=dict(saved_norm=norm,loss=256*np.mean([c['purity'] for c in cuts])-1,cuts=cuts,method='Independent SVD singular values, rather than rho squared',proof=False)
(root/'verification.json').write_text(json.dumps(result,indent=2))
print('SVD verified loss',result['loss'],'norm',norm)
