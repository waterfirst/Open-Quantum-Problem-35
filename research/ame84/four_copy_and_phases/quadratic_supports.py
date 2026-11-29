"""Test zero loss on all projective support representatives and all binary quadratic signs."""
from itertools import combinations
import json
from pathlib import Path
import numpy as np
from projective_supports import MUL, classify

M = np.asarray(MUL)
DIR = Path(__file__).resolve().parent
CUTS = [(0,)+t for t in combinations(range(1,8),3)]


def character_masks(forms, u, v, wv):
    """Independent basis of pairs of binary derivative values on each cut."""
    generators = {}
    basis_values = {}
    for f in forms:
        first = f[u^v]^f[u]^f[v]^f[0]
        second = f[u^wv]^f[u]^f[wv]^f[0]
        pair = sum(int(x)<<i for i,x in enumerate(np.r_[first,second]))
        truth = f.copy()
        while pair and pair.bit_length() in generators:
            pivot = pair.bit_length()
            truth ^= basis_values[pivot]
            pair ^= generators[pivot]
        if pair:
            generators[pair.bit_length()] = pair
            basis_values[pair.bit_length()] = truth
    # Pack the two 35-bit fields independently, retaining a mask of nonzero restrictions.
    lo = np.zeros(1<<len(generators),dtype=np.uint64)
    hi = np.zeros_like(lo)
    for j, g in enumerate(generators.values()):
        half = 1<<j
        lo[half:2*half] = lo[:half] ^ np.uint64(g & ((1<<35)-1))
        hi[half:2*half] = hi[:half] ^ np.uint64(g >> 35)
    lo |= hi
    unique, first = np.unique(lo, return_index=True)
    return list(basis_values.values()),unique,first


def check(points):
    h = np.asarray(points).T
    vectors = np.indices((4,)*8, dtype=np.int8).reshape(8,-1).T
    syndromes = np.bitwise_xor.reduce(M[h[None,:,:],vectors[:,None,:]],axis=-1)
    words = vectors[np.all(syndromes==0,axis=1)]
    assert len(words)==1024
    basis = next(s for s in combinations(range(8),5) if len(np.unique(words[:,s],axis=0))==1024)
    powers = np.array([256,64,16,4,1])
    words = words[np.argsort(words[:,basis]@powers)]
    coords=words[:,basis]
    omega=M[2,coords]@powers
    def direction(cut):
        vals=np.flatnonzero(np.all(words[:,cut]==0,axis=1))
        assert len(vals)==4
        return vals[1]
    u=np.array([direction(cut) for cut in CUTS])
    v=np.array([direction(tuple(i for i in range(8) if i not in cut)) for cut in CUTS])
    field=[]
    herm=[]
    for i,j in combinations(range(5),2):
        for a in (1,2):
            field.append(M[a,M[coords[:,i],coords[:,j]]]>>1)
            herm.append(M[a,M[coords[:,i],M[coords[:,j],coords[:,j]]]]>>1)
    herm.extend((coords[:,i]!=0).astype(int) for i in range(5))
    # Verify the basis spans every alternating polar form on ten logical bits.
    piv={}
    for form in field+herm:
        g=sum(int(form[(1<<i)^(1<<j)]^form[1<<i]^form[1<<j]^form[0])<<k
              for k,(i,j) in enumerate(combinations(range(10),2)))
        while g and g.bit_length() in piv:
            g^=piv[g.bit_length()]
        if g:
            piv[g.bit_length()]=g
    assert len(piv)==45
    # For each cut verify the two families restrict to the two F4-linear /
    # conjugate-linear summands of the 2x2 bilinear forms (axes u,wu and v,wv).
    for terms, conjugate in ((field,False),(herm,True)):
        def derivative(f,x,y):
            return f[x^y]^f[x]^f[y]^f[0]
        for f in terms:
            w=omega[omega[v]] if conjugate else omega[v]
            assert np.array_equal(derivative(f,omega[u],v),derivative(f,u,w))
            w2=omega[omega[omega[v]]] if conjugate else omega[omega[v]]
            assert np.array_equal(derivative(f,omega[u],omega[v]),derivative(f,u,w2))
    basis_f, ma, ia=character_masks(field,u,v,omega[v])
    basis_h, mb, ib=character_masks(herm,u,v,omega[v])
    # Over F4 the map x -> ax+bx^2 is bijective iff exactly one coefficient is nonzero.
    full=np.uint64((1<<35)-1)
    complementary=np.intersect1d(ma,full^mb,assume_unique=True)
    # For an individual cut, two nonzero coefficients give a rank-one binary
    # map and penalty 1. Two zeros give a rank-zero map and penalty 3.
    best = None
    for radius in (0,1,2):
        for changed in combinations(range(35),radius):
            diff = np.uint64(sum(1<<i for i in changed))
            target = full^diff^ma
            pos = np.searchsorted(mb,target)
            hit = np.flatnonzero(mb[np.minimum(pos,len(mb)-1)]==target)
            for j in hit:
                penalty = radius+2*int(diff & (full^ma[j])).bit_count()
                if best is None or penalty < best[0]:
                    best=(penalty,int(ia[j]),int(ib[pos[j]]))
        if best and best[0] <= radius+1:
            break
    result = dict(derivative_ranks=[len(basis_f),len(basis_h)],different_masks=[int(len(ma)),int(len(mb))],
                  complementary_masks=[int(x) for x in complementary],polar_forms_covered=2**45,
                  lower_bound_numerator=min(3,best[0]) if best else 3)
    if best:
        sign_bits=np.zeros(1024,dtype=int)
        for basis_values,selector in zip((basis_f,basis_h),best[1:]):
            for j,f in enumerate(basis_values):
                if selector & (1<<j):
                    sign_bits ^= f
        tensor=np.zeros((4,)*8,dtype=np.int64)
        tensor[tuple(words.T)]=1-2*sign_bits
        exact=[]
        for cut in CUTS:
            other=tuple(i for i in range(8) if i not in cut)
            mat=tensor.transpose(cut+other).reshape(256,256)
            gram=mat@mat.T
            squared=int(np.sum(gram*gram))
            assert squared%4096 == 0
            exact.append(squared//4096-1)
        assert sum(exact) == best[0]
        result.update(attained_numerator=sum(exact),cut_penalties=exact,
                      witness_basis_selectors=list(best[1:]))
        if best[0]<3:
            np.save(DIR/f"quadratic-improved-{best[1]}-{best[2]}.npy",tensor)
    return result


if __name__ == '__main__':
    results=[]
    for orbit in classify()['orbits']:
        results.append(dict(orbit_size=orbit['size'],original=orbit['original'],**check(orbit['representative'])))
    print(json.dumps(results,indent=2))
