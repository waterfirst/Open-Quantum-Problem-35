"""Lift a saved logical factor and partial-trace every six-qubit subsystem."""
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np

from rank13_factor import logical_axes
from rank13_search import hyperplane, seed13
from search import LOW, STRIDE


def apply_pauli(word, vector):
    sites = np.arange(len(vector))
    x, z = word & LOW, word >> STRIDE
    signs = 1.0 - 2.0 * (np.bitwise_count(z & sites) % 2)
    phase = 1j ** ((x & z).bit_count())
    return (phase * signs * vector)[sites ^ x]


def main(path):
    with np.load(path, allow_pickle=False) as data:
        normal = int(data["normal"])
        factor = data["factor"]
        reported = float(data["mean_loss"])
    checks = hyperplane(hyperplane(seed13(), 283), normal)
    axes = logical_axes(checks)
    rng = np.random.default_rng(19)
    zero = rng.standard_normal(8192) + 1j * rng.standard_normal(8192)
    for check in checks + axes[6:]:
        zero = (zero + apply_pauli(check, zero)) / 2
    zero /= np.linalg.norm(zero)
    basis = [zero]
    for x in axes[:6]:
        basis += [apply_pauli(x, column) for column in basis]
    encoder = np.column_stack(basis)
    assert np.max(np.abs(encoder.conj().T @ encoder - np.eye(64))) < 1e-12
    state = (encoder @ factor).reshape((2,)*13 + (13,))
    costs = []
    for kept in combinations(range(13), 6):
        order = kept + tuple(i for i in range(13) if i not in kept) + (13,)
        m = state.transpose(order).reshape(64, -1)
        reduced = m @ m.conj().T
        # This residual equals 64 Tr(rho_A^2)-1 for normalized states.
        costs.append(float(64 * np.linalg.norm(reduced - np.eye(64)/64)**2))
    assert abs(np.linalg.norm(state)-1) < 1e-12
    assert abs(np.mean(costs) - reported) < 1e-12
    print(json.dumps(dict(cuts=len(costs), physical_mean=float(np.mean(costs)),
                          maximum=float(max(costs)), logical_mean=reported,
                          rank=int(np.linalg.matrix_rank(factor))), indent=2))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
