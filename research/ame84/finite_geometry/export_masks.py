"""Generate the Lean input and check it against the finite-geometry enumeration."""
from itertools import combinations
import json
from pathlib import Path
import numpy as np
P=Path(__file__).resolve().parents[1]
root=P/'four_copy_and_phases'
orbits=json.loads((root/'projective-results.json').read_text())['orbits']
checks=json.loads((root/'quadratic-results.json').read_text())
M=np.array([[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]])
v=np.indices((4,)*8,dtype=np.int8).reshape(8,-1).T
cuts=[(0,)+tail for tail in combinations(range(1,8),3)]
full=2**35-1
out=[]
for orbit,old in zip(orbits,checks):
    h=np.asarray(orbit['representative']).T
    words=v[np.all(np.bitwise_xor.reduce(M[h[None,:,:],v[:,None,:]],axis=-1)==0,axis=1)]
    col=next(s for s in combinations(range(8),5) if len(np.unique(words[:,s],axis=0))==1024)
    p=np.array([256,64,16,4,1])
    words=words[np.argsort(words[:,col]@p)]
    x=words[:,col]
    def kernel(c):
        return np.flatnonzero(np.all(words[:,c]==0,axis=1))[1]
    u=np.array([kernel(c) for c in cuts])
    w=np.array([kernel(tuple(i for i in range(8) if i not in c)) for c in cuts])
    omega=(M[2,x]@p)[w]
    ff=[]; hh=[]
    for i,j in combinations(range(5),2):
        for a in (1,2):
            ff.append(M[a,M[x[:,i],x[:,j]]]>>1)
            hh.append(M[a,M[x[:,i],M[x[:,j],x[:,j]]]]>>1)
    hh.extend((x[:,j]!=0).astype(int) for j in range(5))
    def basis(forms):
        piv={}
        for f in forms:
            word=sum(int(b)<<j for j,b in enumerate(np.r_[f[u^w]^f[u]^f[w]^f[0],
                                                          f[u^omega]^f[u]^f[omega]^f[0]]))
            while word and word.bit_length() in piv:
                word^=piv[word.bit_length()]
            if word:piv[word.bit_length()]=word
        return list(piv.values())
    f,h=basis(ff),basis(hh)
    assert [len(f),len(h)]==old['derivative_ranks']
    def select(g,ix):
        acc=0
        for j,w in enumerate(g):
            if ix>>j&1:acc^=w
        return (acc|(acc>>35))&full
    i,j=old['witness_basis_selectors']
    a,b=select(f,i),select(h,j)
    assert (a&b).bit_count()+3*(full^(a|b)).bit_count()==old['attained_numerator']
    out.append(dict(field=f,herm=h,witness=[i,j],witnessMasks=[a,b]))
if __name__=='__main__':
    lines=[]
    for i,orb in enumerate(out):
        for key in ['field','herm']:
            lines.append(f"def {key}{i} : List Nat := "+str(orb[key]))
    print('\n'.join(lines))
