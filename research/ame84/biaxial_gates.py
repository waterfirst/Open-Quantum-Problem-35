"""Test explicit noncommuting two-site rotations on the published graph state."""
from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np


def main():
    phase = Path(__file__).resolve().parent / "oa1024/phase_recombination"
    graph = np.load(phase / "graph-signs.npy").astype(np.int64)
    costs = np.load(phase / "axis-costs.npy")
    bad_side = (0, 1, 3, 6)
    cuts = [(0,) + tail for tail in combinations(range(1, 8), 3)]
    idx = cuts.index(bad_side)
    points = np.arange(graph.size)
    parity = np.array([v.bit_count() % 2 for v in range(graph.size)])
    # Pauli X/Z binary masks ordered from least significant bit of the full state index.
    # P = i^popcount(x & z) X^x Z^z is Hermitian.
    def action(vector, gate):
        x, z = gate
        source = points ^ x
        return 1j ** (x & z).bit_count() * (1 - 2 * parity[z & source]) * vector[source]

    adjacency = []
    for i in range(16):
        adjacency.append(sum(1 << j for j in range(16) if i != j and
                             graph[0]*graph[1 << i]*graph[1 << j]*graph[(1 << i) ^ (1 << j)] < 0))
    useful = []
    for a, b in product(bad_side, sorted(set(range(8)) - set(bad_side))):
        for pa, pb in product(range(1, 16), repeat=2):
            sa, sb = 2*(7-a), 2*(7-b)
            x = ((pa & 3) << sa) | ((pb & 3) << sb)
            z = ((pa >> 2) << sa) | ((pb >> 2) << sb)
            mask = z
            for bit, neighbors in enumerate(adjacency):
                if (x >> bit) & 1:
                    mask ^= neighbors
            axis = (1 + (x & z).bit_count()) % 2
            if mask and costs[idx, axis, mask] < 3:
                useful.append((int(costs[:,axis,mask].sum()), (a,b), (x,z)))
    useful.sort()
    pair = None
    for _, sites, (x,z) in useful:
        for _, other, (u,v) in useful:
            if len(set(sites) & set(other)) == 1 and ((x & v).bit_count() + (u & z).bit_count()) % 2:
                pair = ((sites,(x,z)),(other,(u,v)))
                break
        if pair:
            break
    assert pair, "no anticommuting crossing pair found"
    p, q = (g for _,g in pair)
    assert np.array_equal(action(action(graph,p),q), -action(action(graph,q),p))

    def verify(vector):
        # Gaussian-integer amplitudes. For our grid each modulus is at most 9.
        # Each Gram entry has modulus <=256*81 and the Frobenius sum is <2^53.
        # Double-precision integer products, sums and squares are exact in these bounds.
        assert np.array_equal(vector.real, np.rint(vector.real))
        assert np.array_equal(vector.imag, np.rint(vector.imag))
        assert np.max(np.abs(vector)) <= 9
        norm = int(np.vdot(vector,vector).real)
        tensor = vector.reshape((4,)*8)
        penalties = []
        for cut in cuts:
            perm = cut + tuple(i for i in range(8) if i not in cut)
            mat = tensor.transpose(perm).reshape(256,256)
            gram = mat @ mat.conj().T
            sq = int(np.vdot(gram,gram).real)
            penalties.append(Fraction(256*sq,norm**2)-1)
        return sum(penalties)/35, penalties[idx], sum(x == 0 for x in penalties)

    # tan(theta) in [-1, -1/2, 0, 1/2, 1]; omit scalar normalization in Gram ratios.
    angles = [(1,-1),(2,-1),(1,0),(2,1),(1,1)]
    records = []
    for order, (first,second) in enumerate(((p,q),(q,p))):
        for (m,n),(r,s) in product(angles, repeat=2):
            v = m * graph + 1j*n*action(graph,first)
            v = r*v + 1j*s*action(v,second)
            loss, bad, passed = verify(v)
            records.append(dict(order=order,t1=str(Fraction(n,m)),t2=str(Fraction(s,r)),
                                loss=str(loss),bad_penalty=str(bad),ideal_cuts=passed))
    on = [row for row in records if row["t1"] != "0" and row["t2"] != "0"]
    return dict(sites_1_based=[[i+1 for i in sites] for sites,_ in pair], pauli_masks=[p,q],
                grid_size=len(records), best_loss=str(min(Fraction(row["loss"]) for row in records)),
                best_both_active=min(on,key=lambda row:Fraction(row["loss"])),
                best_bad_cut=min(records,key=lambda row:Fraction(row["bad_penalty"])), observations=records)


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
