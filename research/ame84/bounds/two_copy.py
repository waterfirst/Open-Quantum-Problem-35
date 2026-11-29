from fractions import Fraction as F
from math import comb
from pathlib import Path
import json

def c(n,k):return comb(n,k) if 0<=k<=n else 0

def candidate(n,d):
 x=[F((-1)**i,(d*d-1)**n)*sum(F((-1)**l*c(i,k)*c(n-i,l-k),d**min(i+2*l-2*k,n+i-2*k)) for l in range(n+1) for k in range(max(0,l-(n-i)),min(i,l)+1)) for i in range(n+1)]
 p=[sum(x[l]*sum((-1)**k*c(i,k)*c(n-i,l-k) for k in range(l+1)) for l in range(n+1)) for i in range(n+1)]
 q=[sum(x[l]*c(n-i,l)*d**l for l in range(n-i+1)) for i in range(n+1)]
 assert sum(c(n,i)*(d*(d+1)//2)**(n-i)*(d*(d-1)//2)**i*p[i] for i in range(n+1))==1
 assert sum(c(n,i)*(d*d-1)**i*q[i] for i in range(n+1))==1
 assert all(p[i]==0 for i in range(1,n+1,2))
 # Exact swap moments: Tr(Phi F_T)=d^-min(|T|,n-|T|).
 for t in range(n+1):
  moment=sum(x[i]*sum(c(t,k)*c(n-t,i-k)*d**(2*n-t-i+2*k) for k in range(i+1)) for i in range(n+1))
  assert moment==F(1,d**min(t,n-t))
 # Realignment spectrum: R(I)=d P_phi, R(F)=F.
 a=[sum(c(n-k,j)*x[k+j]*d**(n-k-j) for j in range(n-k+1)) for k in range(n+1)]
 norm=sum(c(n,k)*(d*d-1)**k*abs(a[k]) for k in range(n+1))
 return dict(n=n,d=d,swap_coefficients=list(map(str,x)),eigenvalues=list(map(str,p)),partial_transpose_eigenvalues=list(map(str,q)),positive=min(p)>=0,ppt=min(q)>=0,realignment_trace_norm=str(norm),realignment_pass=norm<=1)
rows=[candidate(n,d) for n,d in [(8,4),(4,2),(4,3),(6,2),(8,3)]]
assert rows[0]['positive'] and rows[0]['ppt']
assert not rows[1]['positive'] and not rows[4]['positive']
assert rows[2]['positive'] and rows[2]['ppt'] and rows[2]['realignment_pass']
assert rows[3]['positive'] and rows[3]['ppt'] and rows[3]['realignment_pass']
result=dict(source='https://pmc.ncbi.nlm.nih.gov/articles/PMC7881147/ equations 35-39',results=rows,limitation='PPT and realignment are necessary, not sufficient, for separability. No higher extension SDP was solved.')
Path(__file__).with_name('two-copy-result.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(rows[0],indent=2))
