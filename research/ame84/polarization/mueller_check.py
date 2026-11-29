"""Lossless Mueller/Jones transformations; full quantum state checked separately."""
import json,itertools
from pathlib import Path
import numpy as np
I=np.eye(2,dtype=complex);X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]],complex);Z=np.diag([1,-1]).astype(complex)
# Convention: S=(I,Q,U,V), Pauli=(I,Z,X,Y).
P=[I,Z,X,Y]
def mueller(u):return np.array([[np.trace(a@u@b@u.conj().T).real/2 for b in P] for a in P])
C=np.array([[1,1],[1j,-1j]],complex)/np.sqrt(2) # H,V -> (H+iV),(H-iV)
D=np.array([[1,1],[1,-1]],complex)/np.sqrt(2)
Q=np.diag([1,1j])
for u in [I,C,D,Q]:
 assert np.allclose(u.conj().T@u,I)
 M=mueller(u)
 for j in range(2):
  rho=np.outer(u[:,j],u[:,j].conj());before=np.array([1,1 if j==0 else -1,0,0]);after=np.array([np.trace(p@rho).real for p in P]);assert np.allclose(M@before,after)
r=json.loads(Path('result.json').read_text());g=r['rows'];n=16
x=np.indices([2]*n,dtype=np.int32).reshape(n,-1);phase=np.zeros(65536,dtype=np.int32)
for i in range(n):
 for j in range(i+1,n):
  if g[i]>>j&1:phase^=x[i]*x[j]
psi=((1-2*phase)/256).astype(complex).reshape([2]*n)
def apply(state,u,axis):return np.moveaxis(np.tensordot(u,state,axes=(1,axis)),0,axis)
def metrics(state):
 purities=[];residual=[]
 for s in itertools.combinations(range(8),4):
  if 0 not in s:continue
  a=tuple(j for i in s for j in (2*i,2*i+1));b=tuple(j for j in range(16) if j not in a)
  v=state.transpose(a+b).reshape(256,256);rho=v@v.conj().T
  purities.append(float(np.sum(abs(rho)**2)));residual.append(float(np.max(abs(rho-I256))))
 return dict(norm=float(np.sum(abs(state)**2)),mean_purity=float(np.mean(purities)),max_purity=max(purities),cuts_passing_at_1e_10=sum(v<1e-10 for v in residual),purities=purities)
I256=np.eye(256)/256
out={'convention':'Stokes I,Q,U,V = I,Z,X,Y; C columns (H+iV)/sqrt(2),(H-iV)/sqrt(2). Handedness labels depend on propagation convention.','mueller':{name:mueller(u).tolist() for name,u in [('identity',I),('linear_to_circular',C),('diagonal_linear',D),('quarter_wave',Q)]},'cases':{}}
for name,us in [('linear',[I]*16),('circular',[C]*16),('mixed_linear_circular',[I,C]*8),('mixed_diagonal_quarterwave',[D,Q]*8)]:
 st=psi.copy()
 for j,u in enumerate(us):st=apply(st,u,j)
 out['cases'][name]=metrics(st)
base=np.array(out['cases']['linear']['purities'])
out['max_purity_change']=max(float(np.max(abs(np.array(v['purities'])-base))) for v in out['cases'].values())
assert out['max_purity_change']<1e-12
out['scope']='Local lossless Mueller-Jones operations only. Not a model of depolarizers, measurement/postselection, or interparty entangling interactions. Numeric checks are not Lean proofs.'
Path('mueller-result.json').write_text(json.dumps(out,indent=2))
print(json.dumps({k:{a:b for a,b in v.items() if a!='purities'} for k,v in out['cases'].items()}));print('max_purity_change',out['max_purity_change'])
