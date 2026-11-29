"""Screen row- and column-orthogonality for the disjoint unions in the supplied sample."""
import json,sys
from collections import Counter
from itertools import combinations
from pathlib import Path
import numpy as np

root,out=map(Path,sys.argv[1:3])
C=np.load(root/'support.npy')
weights=np.array([64,16,4,1])
code=C @ (4**np.arange(7,-1,-1))
choices=np.random.default_rng(42).integers(0,4,(500,8))
cuts=list(combinations(range(8),4))
projections=np.stack([C[:,s]@weights for s in cuts])
powers=4**np.arange(3,-1,-1)
digits=(np.arange(256)[:,None]//powers)%4
pair_i,pair_j=np.triu_indices(8,1)
def singleton_count(rows,cols):
    order=np.argsort(cols).reshape(256,8)
    rows=rows[order]
    a,b=rows[:,pair_i],rows[:,pair_j]
    keys=np.minimum(a,b)*256+np.maximum(a,b)
    return int(np.count_nonzero(np.bincount(keys.ravel(),minlength=65536)==1))
table=[]
for sample,s in enumerate(choices):
    shifted=(C+s)%4
    if len(np.intersect1d(code,shifted @ (4**np.arange(7,-1,-1)))):continue
    ps=np.stack([((digits+s[list(cut)])%4@weights)[p] for p,cut in zip(projections,cuts)])
    both=np.concatenate((projections,ps),axis=1)
    single=[singleton_count(row,col) for row,col in zip(both,both[::-1])]
    budget=sum(max(a,b) for a,b in zip(single[:35],single[::-1][:35]))
    table.append(dict(sample=sample,shift=s.tolist(),bound_numerator=budget,singleton_obstruction=budget>0))
(out/'screen.json').write_text(json.dumps(table))
print('disjoint',len(table),'obstructed',sum(x['singleton_obstruction'] for x in table),'survivors',len(table)-sum(x['singleton_obstruction'] for x in table))
print('first six survivors',[x for x in table if not x['singleton_obstruction']][:6])
print('strict bound above benchmark',sum(x['bound_numerator']>3*8192 for x in table))
