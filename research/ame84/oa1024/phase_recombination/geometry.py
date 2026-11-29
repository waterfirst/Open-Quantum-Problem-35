"""Use additive characters to test all diagonal constraints on the supplied support."""
import sys, json
from pathlib import Path
from itertools import combinations
import numpy as np

source = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent
words = np.load(source/'support.npy')
columns = next(s for s in combinations(range(8),5) if len(np.unique(words[:,s],axis=0))==1024)
indices = words[:,columns] @ np.array([256,64,16,4,1])
words = words[np.argsort(indices)]
assert np.array_equal(words[np.arange(1024)^1],words^words[1])
for shift in (1<<np.arange(10)):
    assert np.array_equal(words[np.arange(1024)^shift],words^words[shift])
cuts = list(combinations(range(8),4))
kernels = [np.flatnonzero(np.all(words[:,cut]==0,axis=1)) for cut in cuts]
characters = np.array([1-2*(v.bit_count()%2) for v in range(1024)])[np.bitwise_and.outer(np.arange(1024),np.arange(1024))]
annihilators = np.array([np.all(characters[k]==1,axis=0) for k in kernels])
assert np.all(annihilators.sum(axis=1)==256)
coverage=annihilators.sum(axis=0)
assert coverage.min()>0
# Independently compute the ordinary real incidence matrix's Gram spectrum by
# an integer Walsh transform of its first column (translation invariance).
gram0=sum((np.isin(np.arange(1024),k)).astype(int) for k in kernels)
assert np.array_equal(characters@gram0,4*coverage)
planes=[]
for t in combinations(range(8),3):
    complement=sorted(set(range(8))-set(t))
    line=np.flatnonzero(np.all(words[:,complement]==0,axis=1))
    if len(line)==1:continue
    plane=np.flatnonzero(np.all(words[:,t]==0,axis=1))
    used=set()
    for cut,k in zip(cuts,kernels):
        if set(t)<=set(cut):used.update(k.tolist())
    missing=sorted(set(plane)-used)
    assert len(plane)==16 and len(missing)==3 and missing[0]^missing[1]==missing[2]
    planes.append(dict(triple=[i+1 for i in t],line=line.tolist(),missing=missing))
if __name__=='__main__':
    print('diagonal coverage histogram',dict(zip(*np.unique(coverage[1:],return_counts=True))))
    print('triple derivative constraints:',planes)
