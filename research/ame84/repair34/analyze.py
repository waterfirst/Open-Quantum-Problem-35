import json,itertools,functools
from pathlib import Path
root=Path(__file__).parent;ns={}
exec((root.parent/'search.py').read_text().split('start=time.time()')[0],ns)
ranks,rank,cuts,M=map(ns.get,['ranks','rank','cuts','M'])
g=json.loads((root.parent/'result.json').read_text())['best_matrix'];baseline=ranks(g);bad=baseline.index(2);a,b=cuts(8)[bad]
cross=[[g[i][j] for j in b] for i in a]
def kernel(mat):
 return [v for v in itertools.product(range(4),repeat=4) if all(functools.reduce(int.__xor__,(M[x][y] for x,y in zip(row,v)),0)==0 for row in mat)]
edges=list(itertools.combinations(range(8),2));report={};best=None
for radius in (1,2):
 hist={};fixed=0;minlost=35;example=None
 for es in itertools.combinations(edges,radius):
  old=[g[i][j] for i,j in es]
  for vals in itertools.product(*[[v for v in range(4) if v!=o] for o in old]):
   for (i,j),v in zip(es,vals):g[i][j]=g[j][i]=v
   rs=ranks(g);lost=[i for i,r in enumerate(rs) if i!=bad and r!=4]
   key=f'bad_rank={rs[bad]},previous_good_lost={len(lost)}';hist[key]=hist.get(key,0)+1
   if rs[bad]==4:
    fixed+=1
    if len(lost)<minlost:
     minlost=len(lost);example=dict(changes=[dict(edge=[i+1,j+1],old=o,new=v) for (i,j),o,v in zip(es,old,vals)],ranks=rs,lost_cuts=[dict(A=[j+1 for j in cuts(8)[i][0]],B=[j+1 for j in cuts(8)[i][1]],rank=rs[i]) for i in lost],loss_numerator=sum(4**(4-r)-1 for r in rs),matrix=[row[:] for row in g])
  for (i,j),o in zip(es,old):g[i][j]=g[j][i]=o
 report[str(radius)]=dict(neighbors=sum(hist.values()),fixed_original_bad_cut=fixed,min_previously_good_cuts_lost=minlost if fixed else None,example=example,histogram=hist)
result=dict(bad_cut=dict(A=[i+1 for i in a],B=[i+1 for i in b],cross_matrix=cross,rank=rank(cross),right_kernel=kernel(cross),left_kernel=kernel(list(map(list,zip(*cross))))),neighborhood=report,scope='Exact radius-1 and radius-2 GF4 edge edits around this single candidate; not a general state no-go')
(root/'result.json').write_text(json.dumps(result,indent=2))
print(json.dumps(dict(bad_cut=result['bad_cut'],summaries={k:{key:value for key,value in v.items() if key not in ('histogram','example')} for k,v in report.items()},best_repair=report['2']['example']),indent=2))
