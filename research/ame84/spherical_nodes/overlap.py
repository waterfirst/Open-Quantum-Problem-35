"""Compare the spherical oriented-volume repair at pi with the earlier four-wave repair."""
from itertools import combinations
import json
import numpy as np
from test_tetra import OUT,load_support,triple_features

def binary_rank(rows):
    piv={}
    for x in rows:
        while x and x.bit_length() in piv:x^=piv[x.bit_length()]
        if x:piv[x.bit_length()]=x
    return len(piv)
def main():
    words,_,_,_=load_support()
    triples,data=triple_features(words)
    ids=np.arange(1024);par=np.array([int(x).bit_count()%2 for x in ids])
    last=par[ids&80]*par[ids&160]
    rank=[]
    for t,d in zip(triples,data):
        v=(d!=0).astype(np.uint8)
        a,b,c=words[:,t].T
        assert np.array_equal(v,1^(a==b)^(b==c)^(c==a))
        polar=[sum(int(v[0]^v[1<<i]^v[1<<j]^v[(1<<i)^(1<<j)])<<j for j in range(10)) for i in range(10)]
        rank.append(binary_rank(polar))
    target=(data[triples.index((0,3,7))]!=0).astype(np.uint8)
    delta=target^last
    # Each column is the truth table of a single-party indicator. Membership
    # of delta in their F2 span proves equivalence by diagonal local signs.
    pack=lambda v:int.from_bytes(np.packbits(v,bitorder='little').tobytes(),'little')
    cols=[pack(words[:,i]==j) for i in range(8) for j in range(4)]
    rr=binary_rank(cols)
    piv={}
    for k,tbl in enumerate(cols):
        x,m=tbl,1<<k
        while x and x.bit_length() in piv:
            v,a=piv[x.bit_length()]; x^=v; m^=a
        if x:piv[x.bit_length()]=(x,m)
    x,m=pack(delta),0
    while x and x.bit_length() in piv:
        v,a=piv[x.bit_length()]; x^=v; m^=a
    assert x==0
    flips=[(i+1,j) for i in range(8) for j in range(4) if m>>(4*i+j)&1]
    compare=np.zeros(1024,np.uint8)
    for i,j in flips:compare^=(words[:,i-1]==j)
    assert np.array_equal(compare,delta)
    return dict(explicit_local_flips=flips,projective_equality_up_to_global_sign=bool(np.all(delta==delta[0])),
                locally_equivalent_by_diagonal_signs=binary_rank(cols+[pack(delta)])==rr,
                triple_polar_ranks={str(r):rank.count(r) for r in set(rank)})
if __name__=='__main__':print(json.dumps(main(),indent=2))
