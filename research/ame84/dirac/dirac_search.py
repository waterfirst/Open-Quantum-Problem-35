"""Four anticommuting Pauli matrices acting on the published AME(8,4) candidate."""
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import json
import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "oa1024/phase_recombination"
CUTS = [(0,) + rest for rest in combinations(range(1, 8), 3)]
TARGET = CUTS.index((0, 1, 3, 6))
N = 65536
LABELS = np.arange(N)
PARITY = np.array([i.bit_count() % 2 for i in range(N)])
SEED = np.load(BASE / "graph-signs.npy").astype(np.int32)
AXES = np.load(BASE / "axis-costs.npy").astype(np.int32)
BASE_COST = np.array([3 if i == TARGET else 0 for i in range(35)])
ROWS = [sum(1 << j for j in range(16) if i != j and
            SEED[0] * SEED[1<<i] * SEED[1<<j] * SEED[(1<<i)^(1<<j)] < 0)
        for i in range(16)]


def best_quadrature_repair(budget=52):
    # Edge weight is the exact sum of the 35 pair scores. A full repair with
    # six distinct pair differences requires all six target scores to be 1.
    # Upper bit records relative phase 0 or pi/2, modulo pi.
    valid = (AXES[TARGET].reshape(-1) == 1) & (np.arange(2*N) % N != 0)
    costs = np.where(valid, AXES.sum(axis=0).reshape(-1), 1000)
    cheapest = int(costs.min())
    limit = budget // 2
    # A quartet of weight at most budget has a vertex with star weight <= budget/2.
    # Translate this vertex to 0 and enumerate only those stars.
    labels = np.flatnonzero(costs <= limit - 2*cheapest)
    labels = labels[np.argsort(costs[labels], kind="stable")]
    weights = costs[labels]
    best, winner = budget + 1, None
    for i, x in enumerate(labels):
        if 3 * weights[i] > limit:
            break
        for j in range(i+1, len(labels)):
            y = labels[j]
            if weights[i] + 2*weights[j] > limit:
                break
            if costs[x^y] > budget - 5*cheapest:
                continue
            end = np.searchsorted(weights, limit - weights[i] - weights[j], side="right")
            zs = labels[j+1:end]
            if not len(zs):
                continue
            totals = weights[i] + weights[j] + costs[x^y] + costs[zs] + costs[zs^x] + costs[zs^y]
            totals[(zs % N) == ((x ^ y) % N)] = 1000  # affine plane with colliding pair differences
            k = np.argmin(totals)
            if totals[k] < best:
                best = int(totals[k])
                winner = [0, int(x), int(y), int(zs[k])]
    assert winner is not None and best <= budget
    return best, winner


def direct(real, imag):
    norm = int(np.sum(real.astype(np.int64)**2 + imag.astype(np.int64)**2))
    results, ideal = [], []
    for cut in CUTS:
        order = cut + tuple(i for i in range(8) if i not in cut)
        def flatten(values):
            return values.reshape((4,)*8).transpose(order).reshape(256, 256)
        a, b = flatten(real), flatten(imag)
        at, bt = a.T.copy(), b.T.copy()
        rr = (a @ at + b @ bt).astype(np.int64)
        ri = (b @ at - a @ bt).astype(np.int64)
        results.append(Fraction(256 * int((rr*rr + ri*ri).sum()), norm**2)-1)
        ideal.append(np.array_equal(256*rr, norm*np.eye(256, dtype=np.int64)) and not ri.any())
    assert ideal == [v == 0 for v in results]
    return results


def graph_flips(mask):
    return SEED * (1 - 2*PARITY[LABELS & mask]).astype(np.int32)


def make_generators(encoded):
    masks = [v % N for v in encoded]
    matrices = []
    actual = np.zeros(N, dtype=np.complex128)
    for i, s in enumerate(masks):
        phase_bit = encoded[i] // N
        # Linear equations x_i.s_j (mod 2) fix all pair anticommutators
        # and the phase (real or imaginary) of the branch i.
        x = next(x for x in range(N) if all((x & t).bit_count()%2 ==
                 (phase_bit if i == j else int(i < j)) for j,t in enumerate(masks) if t))
        gx = 0
        for k,row in enumerate(ROWS):
            if x & (1<<k):
                gx ^= row
        z = s ^ gx
        hermitian_phase = (1j)**((x & z).bit_count()%4)
        branch = hermitian_phase * (1-2*PARITY[(LABELS^x)&z]) * SEED[LABELS^x]
        desired = (1j)**phase_bit * graph_flips(s)
        sign = 1 if branch[0] == desired[0] else -1
        assert np.array_equal(sign * branch, desired)
        actual += sign*branch
        matrices.append((x,z,sign))
    for (x,z,_),(u,v,_) in combinations(matrices,2):
        assert ((x&v).bit_count()+(z&u).bit_count())%2 == 1
    return actual, matrices


def pair_prediction(masks, coeffs):
    # Full list of 35 scores, using Gaussian integers for the unnormalized coefficients.
    weights = [r*r + i*i for r,i in coeffs]
    norm = sum(weights)
    out = BASE_COST.astype(np.int64)*norm**2
    for i,j in combinations(range(len(masks)),2):
        delta = masks[i] ^ masks[j]
        a,b = coeffs[i]
        c,d = coeffs[j]
        real, imag = a*c + b*d, a*d - b*c
        out += 4*(real**2*(AXES[:,0,delta]-BASE_COST) + imag**2*(AXES[:,1,delta]-BASE_COST))
    return [Fraction(int(v), norm**2) for v in out]


def run():
    assert ROWS == list(map(int,(HERE/'adjacency.txt').read_text().split()))
    assert int(AXES[:,:,1:].sum(axis=0).min()) == 3
    minima = [int(AXES[:,j,1:].sum(axis=0)[AXES[TARGET,j,1:]==1].min()) for j in (0,1)]
    assert minima == [7,5]
    assert np.all(AXES[TARGET,:,1:]>=1)
    # For the arbitrary-phase bound both axes must be 1 whenever one is 1;
    # this excludes an exceptional pure-real or pure-imaginary edge case.
    assert np.array_equal(AXES[TARGET,0,1:]==1, AXES[TARGET,1,1:]==1)
    edge_sum, encoded = best_quadrature_repair()
    state, operators = make_generators(encoded)
    masks = [s % N for s in encoded]
    assert len(set(a^b for a,b in combinations(masks,2))) == 6
    mixed = direct(state.real.astype(np.int32), state.imag.astype(np.int32))
    # Check the spectrum of the doubled Dirac matrix via both Gram blocks.
    cut = CUTS[TARGET]
    order = cut + tuple(i for i in range(8) if i not in cut)
    original = SEED.reshape((4,)*8).transpose(order).reshape(256, 256)
    original_gram = (original @ original.T).astype(np.int64)
    assert np.array_equal(original_gram @ original_gram, (N//64)*original_gram)
    assert np.trace(original_gram) == N
    assert np.all(state.imag == 0)
    final = state.real.astype(np.int32).reshape((4,)*8).transpose(order).reshape(256,256)
    final_norm = int(np.sum(final.astype(np.int64)**2))
    for gram in (final @ final.T, final.T @ final):
        assert np.array_equal(256*gram, final_norm*np.eye(256,dtype=np.int64))
    coeffs = [(0,1) if v >= N else (1,0) for v in encoded]
    assert mixed == pair_prediction(masks, coeffs) and mixed[TARGET] == 0
    assert sum(mixed) == 3 + Fraction(edge_sum-18,4)
    # Independent check at complex, unequal coefficients, cut by cut.
    varied = [(2,1), (-1,1), (0,3), (1,0)]
    waves = [graph_flips(s) for s in masks]
    rr = sum(r*v for (r,_),v in zip(varied,waves))
    ii = sum(i*v for (_,i),v in zip(varied,waves))
    assert direct(rr,ii) == pair_prediction(masks,varied)
    return dict(edge_sum=edge_sum, encoded_labels=encoded, masks=masks, pauli_x_z_sign=operators,
                target_rank=256, ideal_cuts=mixed.count(0), exact_loss=str(sum(mixed)/35),
                exact_pair_minima_with_target_one=minima, global_min_pair_score_sum=3,
                conserved_bound_distinct_differences="3/35", full_repair_four_arbitrary_phase_bound="7/35",
                scores={"".join(str(i+1) for i in c):str(v) for c,v in zip(CUTS,mixed)})


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
