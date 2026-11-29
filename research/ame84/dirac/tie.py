"""Realize a nonlocal tied phase-plane witness using four anticommuting Pauli matrices."""
import json
from itertools import combinations
from fractions import Fraction
import numpy as np
from dirac_search import CUTS, HERE, LABELS, N, PARITY, ROWS, SEED, direct, graph_flips

def run():
    scan=json.loads((HERE/'planes.json').read_text())
    a,b=scan['nonlocal_tie_witness']
    t=next(1<<i for i in range(16) if 1<<i not in {0,a,b,a^b})
    labels=[t,t^a,t^b,t^a^b]
    matrices=[];amplitudes=np.zeros(N,np.int32)
    # Every row of B has even parity, compatible with XOR_j s_j=0.
    # B_ij+B_ji=1 (i != j) and B_ii=0 give anticommuting real branches.
    outgoing=[set(),{0,2},{0,3},{0,1}]
    for i,label in enumerate(labels):
        x=next(x for x in range(N) if all((x&u).bit_count()%2==int(j in outgoing[i])
                                          for j,u in enumerate(labels)))
        z=label
        for k,row in enumerate(ROWS):
            if x&(1<<k):z^=row
        phase=(1j)**((x&z).bit_count()%4)
        assert phase.imag==0
        branch=int(phase.real)*(1-2*PARITY[(LABELS^x)&z]).astype(np.int32)*SEED[LABELS^x]
        desired=graph_flips(label)*(-1 if i==3 else 1)
        sign=1 if branch[0]==desired[0] else -1
        assert np.array_equal(branch*sign,desired)
        amplitudes+=sign*branch;matrices.append((x,z,sign))
    assert all(((x&v).bit_count()+(z&u).bit_count())%2
               for (x,z,_),(u,v,_) in combinations(matrices,2))
    assert np.array_equal(amplitudes,2*graph_flips(t)*(1-2*PARITY[LABELS&a]*PARITY[LABELS&b]))
    scores=direct(amplitudes,np.zeros_like(amplitudes))
    assert sum(scores)/35==Fraction(3,35) and scores[CUTS.index((0,1,3,6))]==0
    return dict(plane=[a,b], common_shift=t, four_dirac_matrices_x_z_sign=matrices,
                changed_cross_site_edges=scan['changed_cross_site_edges'],target_rank=256,
                perfect_cuts=scores.count(0),loss=str(sum(scores)/35),
                cut_scores={"".join(str(i+1) for i in cut):str(s) for cut,s in zip(CUTS,scores)})
if __name__=='__main__':print(json.dumps(run(),indent=2))
