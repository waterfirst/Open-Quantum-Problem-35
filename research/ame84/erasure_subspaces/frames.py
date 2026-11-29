"""Exact three-site erasure spectra on seven ququarts paired from 14 graph bits."""
import itertools
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SIGNS = HERE.parent / "oa1024/phase_recombination/graph-signs.npy"
DIM = 4**7
TRIPLES = list(itertools.combinations(range(7), 3))
INDICES = np.arange(DIM, dtype=np.int32)
PARITY = np.array([i.bit_count() % 2 for i in range(DIM)], np.int32)


def original():
    sheets = np.load(SIGNS, allow_pickle=False).reshape(4,DIM).astype(np.int32)
    ref = sheets[0]
    rows = [sum((ref[0]*ref[1<<i]*ref[1<<j]*ref[(1<<i)^(1<<j)] < 0).item() << j
                for j in range(14) if i != j) for i in range(14)]
    labels = []
    for sheet in sheets:
        ratio = ref*sheet*int(ref[0]*sheet[0])
        t = sum(int(ratio[1<<i]<0)<<i for i in range(14))
        assert np.array_equal(1-2*PARITY[INDICES&t],ratio)
        labels.append(t)
    reconstructed = np.full(DIM, int(ref[0]), dtype=np.int32)
    for i,r in enumerate(rows):
        bit = (INDICES>>i)&1
        linear = int(ref[0]*ref[1<<i]<0)
        reconstructed *= 1-2*(bit*(linear^PARITY[INDICES&r&((1<<i)-1)]))
    assert np.array_equal(reconstructed,ref)
    return rows, labels, ref


def erasure_tables(rows):
    """Entry [E,delta] is the X mask of the Pauli on E with that syndrome."""
    tables = np.full((35,DIM),-1,dtype=np.int16)
    for ci, triple in enumerate(TRIPLES):
        bits = [2*(6-j)+b for j in triple for b in (0,1)]
        synd = xmask = np.zeros(1,dtype=np.int32)
        for bit in bits:
            synd = np.r_[synd,synd^(1<<bit)]
            xmask = np.r_[xmask,xmask]
            synd = np.r_[synd,synd^rows[bit]]
            xmask = np.r_[xmask,xmask^(1<<bit)]
        if len(np.unique(synd)) != 4096:
            return None
        tables[ci,synd] = xmask
    return tables


def circulant(weights):
    # Field elements 0,1,w,w+1 with w^2=w+1. An edge has phase (-1)^Tr(wgt*x*y).
    mul = [[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]]
    trace = (0,0,1,1)
    rows = [0]*14
    for i,j in itertools.combinations(range(7),2):
        w = weights[min(j-i,7-j+i)-1]
        for a,b in itertools.product(range(2), repeat=2):
            if trace[mul[w][mul[1<<a][1<<b]]]:
                x,y = 2*i+a,2*j+b
                rows[x] |= 1<<y
                rows[y] |= 1<<x
    return rows


def histogram(values):
    keys,counts = np.unique(values,return_counts=True)
    return {str(int(k)):int(v) for k,v in zip(keys,counts)}


def direct_audit():
    rows,labels,ref = original()
    tables = erasure_tables(rows)
    hits = (tables>=0).sum(axis=0)
    sheets = np.load(SIGNS,allow_pickle=False).reshape((4,)*8).astype(np.int32)
    report = {}
    for erasure,triple in enumerate(TRIPLES):
        order = (0,)+tuple(i+1 for i in triple)+tuple(i+1 for i in range(7) if i not in triple)
        mat = sheets.transpose(order).reshape(4,64,256)
        grams = mat[:,None] @ mat[None,:].swapaxes(-2,-1)
        diag = grams[np.arange(4),np.arange(4)]
        assert np.all(diag==256*np.eye(64,dtype=int))
        costs = (grams.astype(np.int64)**2).sum(axis=(-1,-2))
        diffs = np.bitwise_xor.outer(labels,labels)
        assert np.array_equal(costs,(tables[erasure,diffs]>=0).astype(np.int64)*(2**22))
        report[''.join(str(i+2) for i in triple)] = int(np.count_nonzero(costs)-4)
    assert np.count_nonzero(list(report.values()))==1 and report['247']==12
    # A logical basis rotation can convert every off-diagonal defect into a
    # within-sheet defect, with exactly the same four-dimensional subspace.
    walsh = 1-2*PARITY[np.arange(4)[:,None]&np.arange(4)]
    mixed = (walsh@sheets.reshape(4,-1)).reshape((4,)*8)  # no factor 1/2 yet
    mat = mixed.transpose(0,1,3,6,2,4,5,7).reshape(4,64,256)
    gram = mat[:,None]@mat[None,:].swapaxes(-1,-2)
    diag = gram[np.arange(4),np.arange(4)]
    assert np.all(diag.trace(axis1=-2,axis2=-1)==65536)
    assert np.array_equal(diag.astype(np.int64)@diag.astype(np.int64),4096*diag.astype(np.int64))
    gram[np.arange(4),np.arange(4)] = 0
    assert not np.any(gram)
    # Number of unit-eigenvalue graph labels, and all occurrence counts.
    return dict(labels=labels, reference_histogram=histogram(hits),
                walsh_reference_target=dict(cross_blocks=0,diagonal_ranks=[16]*4,cut_penalty=3),
                exact_AME7_diagonal_blocks=4*35, nonzero_ordered_cross_blocks=report,
                cross_norm_squared_when_nonzero="1/64")


def scan():
    summaries = []
    for weights in itertools.product(range(4),repeat=3):
        tables = erasure_tables(circulant(weights))
        if tables is not None:
            hits = (tables>=0).sum(axis=0)
            summaries.append(dict(weights=weights, min_hits=int(hits.min()), histogram=histogram(hits)))
    return summaries


if __name__=="__main__":
    print(json.dumps(dict(original=direct_audit(),circulant_triples_checked=64,
                          circulant_AME7=scan()),indent=2))
