"""Exact coordinate-coverage tests for unions of translates of the octacode in Z4^8."""
from collections import Counter
from itertools import combinations,product
from pathlib import Path
import json
import numpy as np

GEN = np.array([[3,3,2,3,1,0,0,0],[3,0,3,2,3,1,0,0],
                [3,0,0,3,2,3,1,0],[3,0,0,0,3,2,3,1]])
DIGITS = np.array(list(product(range(4),repeat=4)))
POWERS = np.array([64,16,4,1])


def test():
    words = (DIGITS@GEN)%4
    assert np.unique(words[:,4:]@POWERS).size == 256
    assert np.all((GEN@GEN.T)%4 == 0)
    lee = np.array([0,1,2,1])[words].sum(axis=1)
    assert int(lee[lee>0].min())==6
    reps = np.column_stack((DIGITS,np.zeros((256,4),dtype=int)))
    # Every support translate can be represented uniquely by a shift on the first four columns.
    profiles=[]
    equations=[]
    for cut in combinations(range(8),4):
        w=words[:,cut]
        img=np.unique(w,axis=0)
        profiles.append(len(img))
        if len(img)==256:
            continue
        ids=np.full(256,-1,int)
        for t in DIGITS:
            idt=t@POWERS
            if ids[idt]>=0:
                continue
            subgroup=((img+t)%4)@POWERS
            ids[subgroup]=idt
        labels=ids[reps[:,cut]@POWERS]
        equations.append(labels)
    eq=np.array(equations)
    # For this octacode every deficient projection has index two. The two
    # quotient labels differ by a binary character of the shift quotient.
    assert set(profiles)=={128,256}
    binmat=(eq!=eq[:,:1])
    assert np.all(np.sum(binmat,axis=1)==128)
    mask=np.array([sum(int(v)<<i for i,v in enumerate(row)) for row in binmat.T],dtype=np.int64)
    all_bits=(1<<len(binmat))-1
    one=int(np.sum(mask[1:]==all_bits))
    two=0
    three=0
    balanced=0
    first=None
    for a in range(1,256):
        for b in range(a+1,256):
            common=mask[a]|mask[b]
            two+=int(common==all_bits)
            rest=mask[b+1:]
            covers=(common|rest)==all_bits
            three+=int(np.sum(covers))
            # For a flat four-coset union to give all uniform four-site diagonals,
            # exactly two of its four labels must be 1 on every deficient cut.
            good=covers & ((mask[a]^mask[b]^rest)==0)
            balanced+=int(np.sum(good))
            if first is None and np.any(good):
                first=[0,a,b,b+1+int(np.flatnonzero(good)[0])]
    # Global mass in each of the 16 parity classes has 14 forced zero Walsh coefficients.
    parity=(DIGITS%2)@np.array([8,4,2,1])
    characters=np.array([[((int(y)&f).bit_count()%2) for y in parity] for f in range(16)])
    freqs=[]
    for eq_row in binmat:
        frequency=np.flatnonzero(np.all(characters==eq_row,axis=1))
        assert len(frequency)==1
        freqs.append(int(frequency[0]))
    missing=sorted(set(range(1,16))-set(freqs))
    assert len(set(freqs))==14 and len(missing)==1
    # Reproducible beyond-linear trials. A one-column intersection rules out
    # orthogonality for every state nonzero at every position on that support.
    allowed=[v for v in range(16) if not ((v&missing[0]).bit_count()%2)]
    rng=np.random.default_rng(284635)
    trials=96
    eliminated=0
    first_witness=None
    for trial in range(trials):
        chosen=[int(rng.choice(np.flatnonzero(parity==v))) for v in allowed]
        supp=((reps[chosen,None,:]+words[None,:,:])%4).reshape(-1,8)
        assert len(np.unique(supp,axis=0))==2048
        witness=None
        for tail in combinations(range(1,8),3):
            cut=(0,)+tail
            other=tuple(j for j in range(8) if j not in cut)
            u=supp[:,cut]@POWERS
            v=supp[:,other]@POWERS
            assert np.all(np.bincount(u,minlength=256)==8) and np.all(np.bincount(v,minlength=256)==8)
            if witness is None:
                support_matrix=np.zeros((256,256),np.uint8)
                support_matrix[u,v]=1
                from scipy.sparse import csr_matrix
                S=csr_matrix(support_matrix)
                overlaps=(S@S.T).tocoo()
                hits=np.flatnonzero(overlaps.data==1)
                if len(hits):
                    k=hits[0]
                    r,t=int(overlaps.row[k]),int(overlaps.col[k])
                    columns=np.flatnonzero(support_matrix[r]&support_matrix[t])
                    assert len(columns)==1
                    witness=dict(shifts=chosen,cut=[i+1 for i in cut],rows=[r,t],shared_column=int(columns[0]))
        if witness:
            eliminated+=1
            if first_witness is None:
                first_witness=witness
    return dict(diagonal_forced_nontrivial_walsh_frequencies=sorted(freqs),
                free_nontrivial_walsh_frequency=missing[0],minimum_cosets_for_uniform_marginal_diagonals=8,
                trials_8_cosets=trials,singleton_exclusions=eliminated,first_witness=first_witness,
                minimum_Lee_distance=int(lee[lee>0].min()),
                four_coordinate_image_sizes=dict(Counter(profiles)),coset_count=256,
                translates_normalized_to_contain_original=True,
                full_coverage_2_cosets=one,full_coverage_3_cosets=two,
                full_coverage_4_cosets=three,flat_uniform_diagonal_4_cosets=balanced,
                example_4_cosets=first,number_of_4_coset_sets_tested=255*254*253//6)

if __name__=='__main__':
    print(json.dumps(test(),indent=2))
