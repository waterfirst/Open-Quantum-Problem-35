"""Exact sector probabilities for the published graph and the two-moment polytope."""
from fractions import Fraction
from itertools import combinations
from math import prod
import json
import sys
import numpy as np
from frames import SIGNS, HERE
sys.path.insert(0,str(HERE.parent/'orbital_spin'))
from spin_bounds import spin_squared


def verify():
    spectrum = [0,2,6,12,20]
    allowed = []
    # An extreme point of the nonnegative simplex slice has at most three entries.
    for triple in combinations(range(5),3):
        values = [Fraction(0)]*5
        for i in triple:
            j,k = (spectrum[t] for t in triple if t!=i)
            a = spectrum[i]
            values[i] = Fraction(57-6*(j+k)+j*k,(a-j)*(a-k))
        assert all(sum(v*a**k for v,a in zip(values,spectrum))==m for k,m in enumerate((1,6,57)))
        if min(values)>=0:
            allowed.append(values)
    assert all(sum(p>0 for p in v)==3 for v in allowed)
    bounds = [op(v[2] for v in allowed) for op in (min,max)]
    assert bounds==[Fraction(1,8),Fraction(3,4)]
    # Low bit of each ququart is physical spin, as in the published orbital model.
    state = np.load(SIGNS,allow_pickle=False).reshape((2,2)*8).transpose(
        tuple(range(1,16,2))+tuple(range(0,16,2))).reshape(256,256).astype(np.int64)
    norm = int(np.sum(state**2))
    casimir = spin_squared()
    second = casimir @ state
    moments = [Fraction(int(np.sum(state*second)),norm),Fraction(int(np.sum(second**2)),norm)]
    assert moments==[6,57]
    identity = np.eye(256,dtype=np.int64)
    probabilities = []
    for a in spectrum:
        other = [b for b in spectrum if a!=b]
        numerator = state.copy()
        for b in other:
            numerator = (casimir-b*identity) @ numerator
        probabilities.append(Fraction(int(np.sum(state*numerator)),norm*prod(a-b for b in other)))
    assert sum(probabilities)==1 and all(p>=0 for p in probabilities)
    assert all(sum(p*(a**n) for p,a in zip(probabilities,spectrum))==m
               for n,m in enumerate(moments,1))
    # Squared norms of the centered 2-body and 4-body spin-polynomial coefficients
    # in the project loss metric. Partial fractions count cuts containing their support.
    pair_norm = Fraction(84,4)/Fraction(15,70)
    quartic_norm = 70*Fraction(3*9+18,4)/Fraction(1,70)
    assert (pair_norm,quartic_norm)==(98,55125)
    floors=[(a-6)**2/pair_norm+(a*a-17*a+45)**2/quartic_norm for a in spectrum]
    assert floors==list(map(Fraction,["99/245","41/245","1/125","13/35","11/5"]))
    return dict(moment_filter_denominators=[int(pair_norm),int(quartic_norm)],
                moment_polytope_vertices=[list(map(str,v)) for v in allowed],
                p2_bounds=list(map(str,bounds)),graph_probabilities=list(map(str,probabilities)),
                graph_moments=list(map(str,moments)))


if __name__=='__main__':
    print(json.dumps(verify(),indent=2))
