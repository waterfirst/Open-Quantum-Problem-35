import json,itertools
from pathlib import Path
import numpy as np
r=json.loads(Path('result.json').read_text());g=r['rows'];n=16
assert all(not (g[i]>>i&1) for i in range(n))
assert all((g[i]>>j&1)==(g[j]>>i&1) for i in range(n) for j in range(n))
x=np.indices([2]*n,dtype=np.int32).reshape(n,-1);phase=np.zeros(65536,dtype=np.int32)
for i in range(n):
 for j in range(i+1,n):
  if g[i]>>j&1:phase^=x[i]*x[j]
psi=(1-2*phase).reshape([2]*n);records=[]
# Match C++ ordering: masks in numeric order, bit 0 selected.
for m in range(256):
 if not(m&1) or m.bit_count()!=4:continue
 parties=[i for i in range(8) if m>>i&1];s=tuple(j for i in parties for j in (2*i,2*i+1));t=tuple(i for i in range(n) if i not in s)
 a=psi.transpose(s+t).reshape(256,256);rho=a@a.T
 pnum=int(np.sum(rho.astype(np.int64)**2));pden=65536**2
 expected_rank=r['cut_ranks'][len(records)]
 assert pnum*(2**expected_rank)==pden
 ok=np.array_equal(rho,256*np.eye(256,dtype=np.int32))
 records.append(dict(A=[i+1 for i in parties],maximally_mixed=ok,purity_numerator=pnum,purity_denominator=pden))
passed=sum(v['maximally_mixed'] for v in records)
out=dict(normalized=True,full_cuts=passed,total_cuts=35,average_purity=sum(v['purity_numerator']/v['purity_denominator'] for v in records)/35,ideal_purity=1/256,worst_purity=max(v['purity_numerator']/v['purity_denominator'] for v in records),independent_integer_partial_trace=True,is_AME=passed==35,cuts=records)
Path('verification.json').write_text(json.dumps(out,indent=2));print(json.dumps({k:v for k,v in out.items() if k!='cuts'}))
