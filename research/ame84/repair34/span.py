import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,itertools,json
from pathlib import Path
from scipy.optimize import differential_evolution
import sympy as sp
root=Path(__file__).parent
old=json.loads((root.parent/'result.json').read_text())['best_matrix']
new=json.loads((root/'result.json').read_text())['neighborhood']['2']['example']['matrix']
x=np.indices((4,)*8,dtype=np.int32).reshape(8,-1)
def mul(a,b):return ((a&1)*(b&1)^((a>>1)&1)*((b>>1)&1))|(((a&1)*((b>>1)&1)^((a>>1)&1)*(b&1)^((a>>1)&1)*((b>>1)&1))<<1)
def state(g):
 p=np.zeros(65536,dtype=np.int32)
 for i,j in itertools.combinations(range(8),2):p^=mul(g[i][j],mul(x[i],x[j]))>>1
 return (1-2*p).reshape((4,)*8)
s,t=state(old),state(new);overlap=int(np.sum(s*t));grams=[];perms=[]
for a in itertools.combinations(range(8),4):
 if 0 not in a:continue
 p=a+tuple(i for i in range(8) if i not in a);perms.append(p)
 A=s.transpose(p).reshape(256,256);B=t.transpose(p).reshape(256,256)
 r=A@B.T
 mats=[(A@A.T).astype(np.int64),(B@B.T).astype(np.int64),(r+r.T).astype(np.int64),(r.T-r).astype(np.int64)]
 gram=np.zeros((4,4),dtype=np.int64)
 for i in range(4):
  for j in range(4):
   if (i==3)!=(j==3):continue
   gram[i,j]=np.sum(mats[i]*mats[j])
 grams.append(gram)
g=np.array(grams);q=overlap/65536
u,v=sp.symbols('u v',real=True);c=sp.Matrix([1,u*u+v*v,u,v]);N=1+u*u+v*v+2*sp.Rational(overlap,65536)*u
G=sp.Matrix(sum(g).tolist())/sp.Integer(65536)**2
num=sp.factor(256*(c.T*G*c)[0]/35-N*N)
print('overlap',q,'loss numerator',num,flush=True)
def fun(z):
 theta,phi=z;a=np.cos(theta);b=np.sin(theta);cc=np.array([a*a,b*b,a*b*np.cos(phi),a*b*np.sin(phi)])
 norm=1+2*q*cc[2]
 return 256*np.mean(np.einsum('i,kij,j->k',cc,g.astype(float)/65536**2,cc))/norm**2-1
opt=differential_evolution(fun,[(0,np.pi/2),(-np.pi,np.pi)],seed=31,tol=1e-11,popsize=12,maxiter=150)
th,ph=opt.x;w=(np.cos(th)*s+np.exp(1j*ph)*np.sin(th)*t)/256;w/=np.linalg.norm(w)
ps=[]
for p in perms:
 vals=np.linalg.svd(w.transpose(p).reshape(256,256),compute_uv=False)**2;ps.append(float(vals@vals))
res=dict(overlap_numerator=overlap,overlap_denominator=65536,exact_loss_numerator=str(num),exact_norm_squared=str(N),parameterization='state=(original+(u+i*v)*repair)/sqrt(N); loss=numerator/N^2',numerical_best_loss=float(opt.fun),theta=float(th),phase=float(ph),independent_svd_loss=256*np.mean(ps)-1,purities=ps,integer_gram_matrices=g.tolist(),scope='Only the two-state complex span, not all states')
(root/'span-result.json').write_text(json.dumps(res,indent=2));np.save(root/'span-best.npy',w)
print('best',opt.fun,'independent',res['independent_svd_loss'])
