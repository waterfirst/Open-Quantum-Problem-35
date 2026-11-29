"""Optimize roots of unity by annealed coordinate updates, then cyclic descent."""
from itertools import combinations
import json,sys
from pathlib import Path
import numpy as np
from numba import njit

@njit
def run(roots, phase, left, right, group, ends, edge_list, sweeps, seed):
    np.random.seed(seed)
    n=len(phase)
    z=roots[phase].copy()
    acc=np.zeros(group.max()+1,np.complex128)
    for e in range(len(group)):
        acc[group[e]]+=z[left[e]]*np.conj(z[right[e]])
    best_z=phase.copy()
    best=float(np.vdot(acc,acc).real)
    for s in range(sweeps):
        for v in np.random.permutation(n):
            h=0j
            for ptr in range(ends[v],ends[v+1]):
                e=edge_list[ptr]
                term=z[left[e]]*np.conj(z[right[e]])
                origin=np.conj(acc[group[e]]-term)*term
                h+=origin if left[e]==v else np.conj(origin)
            old=phase[v]
            if s<12:
                # Temperature in the unscaled squared-overlap objective.
                cand=np.random.randint(len(roots))
                increase=2*(h*(roots[cand]*np.conj(z[v])-1)).real
                if increase>0 and np.random.rand()>=np.exp(-increase/(18*(1-s/12))):continue
            else:
                cand=old
                lowest=h.real
                for k in range(len(roots)):
                    value=(h*(roots[k]*np.conj(z[v]))).real
                    if value<lowest-1e-8:lowest=value;cand=k
            if cand==old:continue
            for ptr in range(ends[v],ends[v+1]):
                e=edge_list[ptr]
                if left[e]==v: diff=(roots[cand]-z[v])*np.conj(z[right[e]])
                else: diff=z[left[e]]*np.conj(roots[cand]-z[v])
                acc[group[e]]+=diff
            phase[v]=cand;z[v]=roots[cand]
        f=float(np.vdot(acc,acc).real)
        if f<best:best=f;best_z=phase.copy()
    return best_z,best

out=Path(sys.argv[1])
saved=np.load(out/'survivor.npz');coords=saved['coords']
aidx,bidx=np.triu_indices(8,1)
w=np.array([64,16,4,1]);cuts=[a for a in combinations(range(8),4) if 0 in a]
edges=[];groups=[];base=0;maps=[]
for a in cuts:
    b=tuple(i for i in range(8) if i not in a)
    row,col=coords[:,a]@w,coords[:,b]@w
    maps.append((row,col))
    ids=np.argsort(col).reshape(256,8)
    left,right=ids[:,aidx].ravel(),ids[:,bidx].ravel()
    left,right=np.where(row[left]<row[right],left,right),np.where(row[left]<row[right],right,left)
    _,g=np.unique(row[left]*256+row[right],return_inverse=True)
    groups.append(g+base);base+=g.max()+1
    edges.append(np.stack((left,right)))
left,right=np.concatenate(edges,axis=1)
group=np.concatenate(groups)
vertices=np.r_[left,right];edge_list=np.argsort(vertices)%len(left)
ends=np.r_[0,np.cumsum(np.bincount(vertices))]
results=[]
for m in (6,8):
    roots=np.exp(2j*np.pi*np.arange(m)/m)
    for seed in (123,456):
        initial=np.rint(saved['theta']*m/(2*np.pi)).astype(int)%m if seed==123 else np.random.default_rng(seed).integers(m,size=2048)
        state,score=run(roots,initial,left,right,group,ends,edge_list,34,seed)
        value=score/(35*8192)
        costs=[]
        for row,col in maps:
            matrix=np.zeros((256,256),complex);matrix[row,col]=roots[state]
            gram=matrix@matrix.conj().T-8*np.eye(256)
            costs.append(float(np.vdot(gram,gram).real)/16384)
        assert abs(value-np.mean(costs))<1e-10
        results.append(dict(order=m,seed=seed,loss=value,verified_mean=float(np.mean(costs))))
        np.save(out/f'discrete-{m}-{seed}.npy',state)
        print(results[-1],flush=True)
(out/'discrete.json').write_text(json.dumps(results,indent=2))
