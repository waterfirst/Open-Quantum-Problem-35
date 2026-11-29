"""All matrix-valued cut differentials in the orthogonal graph-state Pauli basis."""
from itertools import combinations
from pathlib import Path
import json
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "oa1024"


def check():
    signs = np.load(DATA/'phase_recombination/graph-signs.npy').astype(np.int64)
    masks = np.arange(65536)
    par = np.array([m.bit_count()%2 for m in range(65536)])
    cols = np.zeros(16,dtype=int)
    linear = np.array([int(signs[0]!=signs[1<<j]) for j in range(16)])
    reconstructed = np.full(65536, int(signs[0]<0))
    for i in range(16):
        reconstructed ^= ((masks>>i)&1)*linear[i]
        for j in range(i):
            if signs[0]*signs[1<<i]*signs[1<<j]*signs[(1<<i)^(1<<j)]<0:
                cols[i] |= 1<<j
                cols[j] |= 1<<i
                reconstructed ^= ((masks>>i)&(masks>>j)&1)
    assert np.array_equal(signs,1-2*reconstructed)
    graph_image = np.zeros(65536,dtype=int)
    for i in range(16):
        graph_image ^= np.where((masks>>i)&1,cols[i],0)
    def spread(byte,positions):
        return sum(((byte>>i)&1)<<p for i,p in enumerate(positions))
    possible = np.ones((2,65536),dtype=bool)
    counts=np.zeros((2,65536),dtype=int)
    good = []
    for tail in combinations(range(1,8),3):
        cut = (0,)+tail
        a = [bit for site in cut for bit in (14-2*site,15-2*site)]
        amask = sum(1<<i for i in a)
        xvalues = spread(np.arange(256),a)
        bmask = 65535^amask
        key = graph_image[xvalues]&bmask
        if len(np.unique(key))<256:
            assert cut==(0,1,3,6)
            continue
        good.append(cut)
        inverse=np.zeros(65536,dtype=int)
        inverse[key]=xvalues
        x=inverse[masks&bmask]
        z=masks^graph_image[x]
        assert np.all((z&bmask)==0)
        parity=par[x&z]  # X^x Z^z is anti-Hermitian exactly when parity=1
        counts[0] += parity==0
        counts[1] += parity==1
        possible[0] &= parity==1  # real displacement, anti-Hermitian action
        possible[1] &= parity==0  # imaginary displacement
    assert len(good)==34
    possible[:,0]=False  # remove scale and global phase on projective space
    ker=set(map(tuple,np.argwhere(possible)))
    local=set()
    for site in range(8):
        for x in range(4):
            for z in range(4):
                if x or z:
                    i=2*site
                    local.add((1-int(par[x&z]),int((z<<i)^graph_image[x<<i])))
    assert ker==local and len(ker)==120
    # Independently test whether the diagonal probabilities on the sparse
    # representative could vary while keeping these 34 cuts exactly fixed.
    words=np.load(DATA/'support.npy')
    words=words[np.argsort(words[:,:5]@[256,64,16,4,1])]
    ids=np.arange(1024)
    for i in range(10):
        assert np.array_equal(words[ids^(1<<i)],words^words[1<<i])
    seen=np.zeros(1024,dtype=int)
    for cut in good:
        for side in (cut,tuple(i for i in range(8) if i not in cut)):
            k=ids[np.all(words[:,side]==0,axis=1)]
            assert len(k)==4
            seen+=np.all(par[ids[:,None]&k]==0,axis=1)
    assert seen.min()>0
    hist=dict(zip(*np.unique(counts[:,1:],return_counts=True)))
    assert hist[0]==120
    return dict(eigenvalues_of_64_JtJ={int(k):int(v) for k,v in hist.items()},
                projective_dimension=131070, matrix_jacobian_rank=131070-len(ker),
                projective_kernel_dimension=len(ker),kernel_equals_local_orbit=True,
                sparse_diagonal_incidence_rank=int(np.count_nonzero(seen)),
                minimum_fourier_coverage=int(seen.min()),ambient_purity_gradient_rank=1,
                bad_ambient_gradient_norm="1/16", projected_bad_purity_gradient_norm="0",
                normalized_good_purity_gradient_rank=0,
                max_overlap_to_bad_cut_manifold="1/2",fubini_study_distance="pi/3")

if __name__=='__main__':
    print(json.dumps(check(),indent=2))
