"""Build the minimizing state, verify the 35 dense Gram matrices and inspect graph directions."""
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'erasure_subspaces'))
from frames import INDICES, PARITY, TRIPLES, original, circulant


def graph_state(rows):
    signs=np.ones(len(INDICES),dtype=np.int32)
    for i,r in enumerate(rows):
        signs *= 1-2*(((INDICES>>i)&1)*PARITY[INDICES&r&((1<<i)-1)])
    return signs


def sheets(graph,t,eta,labels):
    pivot=t&-t
    labels=np.asarray(labels)
    first=graph*(1-2*PARITY[INDICES&(labels[:,None]&~pivot)])
    second=first*(1-2*(labels[:,None]&pivot!=0))*(1-2*PARITY[INDICES&t])
    if t==0:
        return first,np.zeros_like(first)
    if eta==1:
        return first+second,np.zeros_like(first)
    return first,second


def direct(graph,t,eta,labels):
    real,imag=sheets(graph,t,eta,labels)
    scale=int(np.sum(real**2+imag**2,dtype=np.int64))
    scores={}
    bad=[]
    for triple in TRIPLES:
        order=(0,)+tuple(i+1 for i in triple)+tuple(i+1 for i in range(7) if i not in triple)
        r,i=[a.reshape((4,)*8).transpose(order).reshape(256,256) for a in (real,imag)]
        g=r@r.T+i@i.T
        h=i@r.T-r@i.T
        square=g.astype(np.int64)**2+h.astype(np.int64)**2
        score=Fraction(256*int(square.sum()),scale**2)-1
        cross=square.reshape(4,64,4,64).sum(axis=(1,3))
        np.fill_diagonal(cross,0)
        key='1'+''.join(str(i+2) for i in triple)
        scores[key]=dict(score=str(score),cross=str(Fraction(256*int(cross.sum()),scale**2)))
        if score:
            rank=Fraction(256,score+1)
            # Integer Gram idempotence up to scale certifies the flat spectrum and rank.
            r64,h64=g.astype(np.int64),h.astype(np.int64)
            assert rank.denominator==1 and scale%int(rank)==0
            mult=scale//int(rank)
            assert np.array_equal(r64@r64-h64@h64,mult*r64)
            assert np.array_equal(r64@h64+h64@r64,mult*h64)
            bad.append(dict(cut=key,rank=int(rank)))
    loss=sum(Fraction(r['score']) for r in scores.values())/35
    return dict(label_order=list(map(int,labels)),displacement=t,eta=eta,
                normalization_squared=scale,loss=str(loss),defective=bad,cuts=scores)


def real_graph_rows(rows,t,labels):
    # The eta=-1 phase (1+i*(-1)^parity)/sqrt(2) is locally equivalent
    # to a binary quadratic clique on the parity bits.
    pivot=t&-t
    a,b=labels[2]&~pivot,labels[1]&~pivot
    g=list(rows)+[b,a]
    for i in range(14):
        g[i]|=((b>>i)&1)<<14 | ((a>>i)&1)<<15
    q=t | (bool(labels[1]&pivot)<<14) | (bool(labels[2]&pivot)<<15)
    for i in range(16):
        if q>>i&1:
            g[i]^=q^(1<<i)
    return g


def graph_directions(rows):
    indices=np.arange(65536,dtype=np.int32)
    parity=np.array([i.bit_count()%2 for i in range(256)])
    byte=np.arange(256)
    total=np.zeros((2,len(indices)),dtype=np.int32)
    for triple in TRIPLES:
        sites=(0,)+tuple(i+1 for i in triple)
        ax=[2*(7-i)+j for i in sites for j in (0,1)]
        bx=[i for i in range(16) if i not in ax]
        def pack(bits):
            return sum(((indices>>bit)&1)<<k for k,bit in enumerate(bits))
        image=np.zeros(256,dtype=np.int32)
        for k,bit in enumerate(ax):
            cross=sum(((rows[bit]>>j)&1)<<l for l,j in enumerate(bx))
            image ^= ((byte>>k)&1)*cross
        kernel=byte[image==0]
        defect=len(kernel).bit_length()-1
        inverse=np.full(256,-1); inverse[image]=byte
        u,v=pack(ax),pack(bx)
        outside=np.any(parity[byte[:,None]&kernel],axis=1)[u]
        inside=inverse[v]>=0
        bit=parity[np.maximum(inverse[v],0)&u]
        for j in range(2):
            extra=inside & (outside | (bit==j))
            # Integer cut cost after a real or imaginary balanced superposition.
            total[j]+=(1<<(defect-outside.astype(int)+extra.astype(int)))-1
    best=int(total[:,1:].min())
    j,t=np.argwhere(total[:,1:]==best)[0]
    return dict(minimum_numerator=best,mask=int(t)+1,axis=int(j),
                counts_at_or_below_3={str(k):int((total[:,1:]==k).sum()) for k in range(4)},
                equal_directions=[(int(j),int(i)) for j,i in np.argwhere(total==3) if i])


if __name__=='__main__':
    graph=circulant((1,1,2)); labels=[0,3290,14258,15208]; t=891
    result=direct(graph_state(graph),t,-1,labels)
    directions=graph_directions(real_graph_rows(graph,t,labels))
    print(result['loss'],result['defective'],directions['counts_at_or_below_3'])
