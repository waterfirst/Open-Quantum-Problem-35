import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,itertools,json
from pathlib import Path
p=Path(__file__).parent;v=np.load(p/'best-state.npy');norm=float(np.linalg.norm(v));v=v/norm;ps=[];res=[]
for s in itertools.combinations(range(8),4):
 if 0 not in s:continue
 a=tuple(j for i in s for j in (2*i,2*i+1));b=tuple(j for j in range(16) if j not in a)
 sv=np.linalg.svd(v.reshape([2]*16).transpose(a+b).reshape(256,256),compute_uv=False)
 ps.append(float(np.sum(sv**4)));res.append(float(np.max(abs(sv**2-1/256))))
out={'saved_norm':norm,'mean_purity_svd':float(np.mean(ps)),'loss_svd':float(256*np.mean(ps)-1),'max_eigenvalue_error':max(res),'cuts_passing_eigenvalues_at_1e_8':sum(x<1e-8 for x in res),'all_cuts_verified':35,'ame_claim':False}
r=json.loads((p/'result.json').read_text());assert abs(out['loss_svd']-r['best']['loss'])<1e-10
(p/'independent-verification.json').write_text(json.dumps(out,indent=2));print(json.dumps(out))
