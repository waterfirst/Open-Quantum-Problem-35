"""Lower bound for the loss of every ordered tetrahedral Gram state."""
from fractions import Fraction as F
from math import comb
from itertools import combinations
from pathlib import Path
import json
import numpy as np
from test_tetra import parity

def bound():
    c=[F(s) for s in parity()['binomial_polynomial']]
    # A local witness W_A is averaged over all 70 four-site subsets.
    # Each j-body term occurs with probability C(4,j)/C(8,j).
    coeff=[c[j]*F(comb(8,j),comb(4,j)) for j in range(5)]
    # Accumulate on four sites in exact integer arithmetic. P_swap=|a-b><a-b|/2.
    from math import lcm
    denom=lcm(*[(q/2**j).denominator for j,q in enumerate(coeff)])
    W=np.zeros((256,256),dtype=np.int64)
    I=np.eye(4,dtype=np.int64)
    for a,b in combinations(range(4),2):
        v=I[a]-I[b];twoP=np.outer(v,v)
        for j,q in enumerate(coeff):
            for S in combinations(range(4),j):
                term=np.array([[1]],dtype=np.int64)
                for i in range(4):term=np.kron(term,twoP if i in S else I)
                W+=int(q*denom/2**j)*term
    mu=F(int(np.trace(W)),256*denom)
    assert mu==-6*F(13,2048)
    var=F(int(np.sum(W*W)),256*denom**2)-mu**2
    # HS Cauchy-Schwarz on each rho_A, then Jensen on 70 equal-size cuts.
    lower=mu**2/var
    assert 0<lower<F(3,35)
    return dict(mixed_mean=str(mu),mixed_variance=str(var),
                all_gram_states_loss_at_least=str(lower),decimal=float(lower))
if __name__=='__main__':
    print(json.dumps(bound(),indent=2))
