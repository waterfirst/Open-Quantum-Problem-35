"""Arbitrary complex superpositions in binary standing-wave mode planes of the signed OA."""
from pathlib import Path
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'four_copy_and_phases'))
from hadamard_phases import load_support

def geometry():
    words,signs,cuts,blocks=load_support()
    ids=np.arange(1024)
    for dx in 1<<np.arange(10):
        assert np.array_equal(words[ids^dx],words^words[dx])
    U=np.array([ids[np.all(words[:,c]==0,axis=1)] for c in cuts])
    V=np.array([ids[np.all(words[:,tuple(i for i in range(8) if i not in c)]==0,axis=1)] for c in cuts])
    assert np.all(V[:,0]==0) and np.all((V[:,1]^V[:,2])==V[:,3])
    rect=signs[0]*signs[U[:,:,None]]*signs[V[:,None,:]]*signs[U[:,:,None]^V[:,None,:]]
    for x in ids:
        assert np.array_equal(rect,signs[x]*signs[x^U[:,:,None]]*signs[x^V[:,None,:]]*signs[x^U[:,:,None]^V[:,None,:]])
    assert np.all(rect[:,:,3]==rect[:,:,1]*rect[:,:,2])
    target=(rect[:,:,1]<0).astype(np.uint8)+2*(rect[:,:,2]<0)
    parity=np.array([int(i).bit_count()%2 for i in ids],dtype=np.uint8)
    return U,V,target,parity

def weights(U,V,target,parity):
    ids=np.arange(1024)
    u=parity[ids[:,None,None]&U]
    v=parity[ids[:,None]&V[:,1]]+2*parity[ids[:,None]&V[:,2]]
    pairs=np.array([(p,q) for p in ids[1:] for q in range(p+1,1024) if q<(int(p)^q)])
    assert len(pairs)==1023*1022//6
    W=np.empty((len(pairs),4,4),dtype=np.uint8)
    for start in range(0,len(pairs),256):
        pair=pairs[start:start+256]
        p,q=pair.T
        a=u[p]+2*u[q]
        indices=(a+4*np.arange(len(pair))[:,None,None]).ravel()
        for k,restriction in enumerate([np.zeros_like(v[p]),v[p],v[q],v[p]^v[q]]):
            # A character sum over a two-dimensional kernel is 4 if equal, otherwise 0.
            keep=restriction[:,:,None]==target
            hist=np.bincount(indices,weights=keep.ravel(),minlength=4*len(pair))
            W[start:start+len(pair),:,k]=hist.reshape(-1,4)
    assert np.all(W[:,:,0].sum(axis=1)==38)
    return pairs,W
