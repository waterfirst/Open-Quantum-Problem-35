"""Exhaust all binary quadratic signs on the 10 logical bits of the OA."""
from geometry import words, columns, kernels, cuts, source
import numpy as np
import json
from pathlib import Path
from itertools import combinations
import sys

out = Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).parent
mul = np.array([[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]])
coords = words[:,columns]
index = np.arange(1024)
omega = mul[2,coords]@np.array([256,64,16,4,1])
sides = [(kernels[i][1], kernels[cuts.index(tuple(j for j in range(8) if j not in cut))][1]) for i,cut in enumerate(cuts) if 0 in cut]
left,right=np.array(sides).T
def derivative(f,u,v):
    return f[u^v]^f[u]^f[v]^f[0]
def pair_word(f):
    bits = np.stack([derivative(f,left,right),derivative(f,left,omega[right])],axis=1).ravel()
    return sum(int(bit)<<i for i,bit in enumerate(bits))

field_terms=[]; hermitian_terms=[]
for i,j in combinations(range(5),2):
    for c in (1,2):
        field_terms.append(mul[c,mul[coords[:,i],coords[:,j]]]>>1)
        hermitian_terms.append(mul[c,mul[coords[:,i],mul[coords[:,j],coords[:,j]]]]>>1)
for i in range(5):
    hermitian_terms.append((coords[:,i]!=0).astype(int))

def independent(terms):
    pivots={}
    originals=[]
    for i,f in enumerate(terms):
        w=pair_word(f)
        while w and w.bit_length() in pivots:w^=pivots[w.bit_length()]
        if w:
            pivots[w.bit_length()]=w
            originals.append(i)
    return originals
def masks(terms):
    inds=independent(terms)
    # Store 35-bit zero/nonzero flags separately from the parameters.
    x=np.array([0],dtype='uint64');y=x.copy()
    for i in inds:
        w=pair_word(terms[i])
        p=sum(((w>>(2*j))&1)<<j for j in range(35))
        q=sum(((w>>(2*j+1))&1)<<j for j in range(35))
        x=np.r_[x,x^np.uint64(p)];y=np.r_[y,y^np.uint64(q)]
    return inds,x|y
ia,ma=masks(field_terms);ib,mb=masks(hermitian_terms)
# The polar forms really span all 45 binary alternating basis coordinates.
def polar_basis_rank(terms):
    piv={}
    for f in terms:
        w=sum(int(derivative(f,1<<i,1<<j))<<k for k,(i,j) in enumerate(combinations(range(10),2)))
        while w and w.bit_length() in piv:w^=piv[w.bit_length()]
        if w:piv[w.bit_length()]=w
    return len(piv)
assert polar_basis_rank(field_terms+hermitian_terms)==45
for f in field_terms:
    assert np.all(derivative(f,omega[left],right)==derivative(f,left,omega[right]))
for f in hermitian_terms:
    assert np.all(derivative(f,omega[left],right)==derivative(f,left,omega[omega[right]]))
full=(1<<35)-1
am,ai=np.unique(ma,return_index=True);bm,bi=np.unique(mb,return_index=True)
exact=np.intersect1d(am,full^bm)
def word(mask,group,inds):
    f=np.zeros(1024,dtype=int)
    for i,j in enumerate(inds):
        if int(mask)>>i&1:f^=group[j]
    return f
# Search the nearest Hamming mismatch across the two families, up to two failed cuts.
def probe():
    best=None
    for r in (0,1,2):
        if best and best[0]<=r: break
        for js in combinations(range(35),r):
            dif=sum(1<<j for j in js)
            target=(full^dif)^bm
            pos=np.searchsorted(am,target);ok=(am[np.minimum(pos,len(am)-1)]==target)
            loc=np.flatnonzero(ok)
            if loc.size:
                # A mismatch with double nonzero has rank 1; double zero has rank 0.
                for k in loc:
                    penalty=r+2*((~int(bm[k]))&dif).bit_count()
                    if best is None or penalty<best[0]:best=(penalty,int(ai[pos[k]]),int(bi[k]),js)
                    if penalty==r:break
            if best and best[0]==r:break
    return best
best=probe()
summary=dict(reduced_ranks=[len(ia),len(ib)],support_pattern_counts=[len(am),len(bm)],binary_quadratic_forms=2**45,
             compatible_mask_count=len(exact),max_examined_near_radius=2)
if best:
    penalty,a,b,js=best
    f=word(a,field_terms,ia)^word(b,hermitian_terms,ib)
    signs=1-2*f
    np.save(out/'quadratic-signs.npy',signs)
    summary.update(nearest_example_loss_numerator=penalty,nearest_example_bad_cuts=list(js))
else:
    f=word(int(ai[np.argmax([int(x).bit_count() for x in am])]),field_terms,ia)
    np.save(out/'quadratic-signs.npy',1-2*f)
summary['field_alone_best_passing']=max(int(x).bit_count() for x in am)
summary['hermitian_alone_best_passing']=max(int(x).bit_count() for x in bm)
print(summary,flush=True)
(out/'quadratic-result.json').write_text(json.dumps(summary,indent=2))
