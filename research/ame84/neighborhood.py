import itertools,json
from pathlib import Path
root=Path(__file__).parent
ns={};exec((root/'search.py').read_text().split('start=time.time()')[0],ns)
ranks=ns['ranks'];g=json.loads((root/'result.json').read_text())['best_matrix'];edges=list(itertools.combinations(range(8),2));hist={};count=0;maxscore=0;solution=None
for k in (1,2):
 for es in itertools.combinations(edges,k):
  old=[g[i][j] for i,j in es]
  for vals in itertools.product(*(tuple(v for v in range(4) if v!=o) for o in old)):
   for (i,j),v in zip(es,vals):g[i][j]=g[j][i]=v
   rs=ranks(g);score=rs.count(4);hist[score]=hist.get(score,0)+1;maxscore=max(maxscore,score);count+=1
   if score==35:solution=[row[:] for row in g]
  for (i,j),v in zip(es,old):g[i][j]=g[j][i]=v
out=dict(changed_edges=[1,2],neighbors=count,best_full_rank_cuts=maxscore,score_histogram=hist,solution=solution,scope='Exhaustive radius-two edge-weight neighborhood of one candidate only')
(root/'neighborhood.json').write_text(json.dumps(out,indent=2));print(json.dumps(out))
