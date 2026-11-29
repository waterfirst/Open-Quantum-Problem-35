"""Verify the null directions of the exact projective-space Hessian."""
from pathlib import Path
import sys,json
import numpy as np
out=Path(sys.argv[2]);g=np.load(out/'graph-signs.npy');scores=np.load(out/'axis-costs.npy')
cost=scores.sum(axis=0).astype(int);zero={(int(j),int(t)) for j,t in np.argwhere(cost==3) if t}
graph_rows=[]
for i in range(16):
    mask=0
    for k in range(16):
        if i!=k and g[0]*g[1<<i]*g[1<<k]*g[(1<<i)^(1<<k)]<0:
            mask|=1<<k
    graph_rows.append(mask)
tangents=set()
for site in range(8):
    for x2 in range(4):
        for z2 in range(4):
            if x2==z2==0:continue
            x=x2<<(2*site)
            t=z2<<(2*site)
            for bit,row in enumerate(graph_rows):
                if x>>bit&1:t^=row
            j=1-((x2&z2).bit_count()%2)
            tangents.add((j,t))
assert len(tangents)==120 and tangents==zero
positive=cost[:,1:]-3
assert positive.min()==0
smallest=int(positive[positive>0].min())
from fractions import Fraction
report=dict(projective_real_dimension=131070,zero_directions=len(zero),positive_directions=int((positive>0).sum()),
            local_unitary_generators_match_kernel=True,smallest_positive_curvature=str(Fraction(8*smallest,35)))
print(report);(out/'curvature.json').write_text(json.dumps(report,indent=2))
