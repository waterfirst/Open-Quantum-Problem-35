"""Bounded GF(4) graph-state ansatz search, not a proof about all AME states."""
import itertools,json,random,time
from pathlib import Path
M=((0,0,0,0),(0,1,2,3),(0,2,3,1),(0,3,1,2))
INV=(0,1,3,2)
def rank(a):
 a=[r[:] for r in a]; r=0
 for c in range(len(a[0])):
  p=next((i for i in range(r,len(a)) if a[i][c]),None)
  if p is None: continue
  a[r],a[p]=a[p],a[r]
  a[r]=[M[INV[a[r][c]]][v] for v in a[r]]
  for i in range(len(a)):
   if i!=r and a[i][c]:
    f=a[i][c]; a[i]=[x^M[f][y] for x,y in zip(a[i],a[r])]
  r+=1
  if r==len(a):break
 return r
def cuts(n):
 return [(s,tuple(i for i in range(n) if i not in s)) for s in itertools.combinations(range(n),n//2) if 0 in s]
def ranks(g):return [rank([[g[i][j] for j in t] for i in s]) for s,t in cuts(len(g))]
def matrix(n,values):
 g=[[0]*n for _ in range(n)]
 for (i,j),v in zip(itertools.combinations(range(n),2),values):g[i][j]=g[j][i]=v
 return g
# Known controls: all 64 binary four-party graphs fail, GF(4) has a positive control.
assert max(sum(r==2 for r in ranks(matrix(4,v))) for v in itertools.product(range(2),repeat=6))<3
positive=next(matrix(4,v) for v in itertools.product(range(4),repeat=6) if ranks(matrix(4,v))==[2]*3)
# Independent enumeration of the kernel validates the rank routine over GF(4).
def kernel_size(a):
 return sum(all(__import__('functools').reduce(int.__xor__,(M[x][y] for x,y in zip(row,v)),0)==0 for row in a) for v in itertools.product(range(4),repeat=len(a[0])))
rng=random.Random(20261129)
for _ in range(20):
 a=[[rng.randrange(4) for j in range(4)] for i in range(4)]
 assert kernel_size(a)==4**(4-rank(a))
start=time.time(); best=-1; bestg=None; tested=0; hist={}
def consider(g):
 global best,bestg,tested
 rs=ranks(g); score=sum(r==4 for r in rs);tested+=1;hist[score]=hist.get(score,0)+1
 if score>best:best=score;bestg=[r[:] for r in g];print('best',best,'of 35 after',tested,flush=True)
 return score
# Exhaust the 256 symmetric circulant matrices (four edge-distance weights).
for v in itertools.product(range(4),repeat=4):
 g=[[0 if i==j else v[min((i-j)%8,(j-i)%8)-1] for j in range(8)] for i in range(8)]
 consider(g)
circulant_best=best
# Independent random samples, followed by bounded local search with random restarts.
for _ in range(3000):consider(matrix(8,[rng.randrange(4) for _ in range(28)]))
g=[r[:] for r in bestg];score=best
for k in range(5000):
 if k%500==0 and k:g=matrix(8,[rng.randrange(4) for _ in range(28)]);score=consider(g)
 i,j=rng.sample(range(8),2);old=g[i][j];new=(old+rng.randrange(1,4))%4;g[i][j]=g[j][i]=new
 s=consider(g)
 if s>=score or rng.random()<0.015:score=s
 else:g[i][j]=g[j][i]=old
 if best==35:break
rs=ranks(bestg)
for (s,t),r in zip(cuts(8),rs):assert kernel_size([[bestg[i][j] for j in t] for i in s])==4**(4-r)
result=dict(seed=20261129,ansatz='symmetric zero-diagonal GF(4) adjacency, polynomial x^2+x+1',evaluations=tested,circulant_total=256,circulant_best=circulant_best,best_full_rank_cuts=best,total_unique_balanced_cuts=35,best_matrix=bestg,cut_ranks=rs,rank_histogram={str(r):rs.count(r) for r in set(rs)},positive_control_AME44=positive,kernel_checks='passed',seconds=time.time()-start,solved=best==35,limitation='Finite ansatz search. Failure is not nonexistence. A candidate still requires state-level and Lean proof.')
Path(__file__).with_name('result.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result),flush=True)
