"""Independent state-vector check with integer partial traces, no rank routine."""
import itertools,json
from pathlib import Path
import numpy as np
root=Path(__file__).parent
r=json.loads((root/'result.json').read_text());g=r['best_matrix'];n=8;d=4
# Independent polynomial arithmetic in F2[a]/(a^2+a+1).
def mul(a,b):
 a0=a&1;a1=(a>>1)&1;b0=b&1;b1=(b>>1)&1
 return ((a0*b0)^(a1*b1)) | (((a0*b1)^(a1*b0)^(a1*b1))<<1)
x=np.indices([d]*n,dtype=np.int32).reshape(n,-1)
phase=np.zeros(d**n,dtype=np.int32)
for i in range(n):
 for j in range(i+1,n):phase^=mul(g[i][j],mul(x[i],x[j]))>>1
signs=(1-2*phase).reshape([d]*n)
passed=0;failed=[]
for s in itertools.combinations(range(n),n//2):
 if 0 not in s:continue
 t=tuple(i for i in range(n) if i not in s)
 a=signs.transpose(s+t).reshape(256,256)
 rho_num=a@a.T # actual normalized density is rho_num / 65536
 ok=np.array_equal(rho_num,256*np.eye(256,dtype=np.int32))
 if ok:passed+=1
 else:
  purity_num=int(np.sum(rho_num.astype(np.int64)**2))
  failed.append(dict(A=[i+1 for i in s],B=[i+1 for i in t],purity_numerator=purity_num,purity_denominator=65536**2,purity=purity_num/(65536**2)))
out=dict(normalization_squared=int(np.sum(signs.astype(np.int64)**2))/65536,passed=passed,total=35,failed=failed,method='Exact integer partial traces of 65536 signed amplitudes; amplitudes are signs/256',is_AME=passed==35)
assert out['normalization_squared']==1 and passed==r['best_full_rank_cuts']
(root/'state-verification.json').write_text(json.dumps(out,indent=2));print(json.dumps(out))
