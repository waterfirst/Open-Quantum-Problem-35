"""Exact Pauli-coset search for six-uniform mixtures of thirteen qubits."""

from collections import Counter
from itertools import combinations
import json

import numpy as np

from search import LOW, STRIDE, anticommutes, basis_of, quotient_basis, span, weight


def seed13():
    """Pandya, Appendix B.2, eq. (12), shortened on sites 0 and 1."""
    seed = "XYXIXYIZZXIIIII"
    rotation = str.maketrans("XYZ", "ZXY")
    generators = []
    for shift in range(6):
        shifted = seed[-shift:] + seed[:-shift] if shift else seed
        for word in (shifted, shifted.translate(rotation)):
            x = sum((symbol in "XY") << i for i, symbol in enumerate(word))
            z = sum((symbol in "ZY") << i for i, symbol in enumerate(word))
            generators.append(x | (z << STRIDE))
    assert len(basis_of(generators)) == 12
    shortened = []
    for word in span(generators):
        x, z = word & LOW, word >> STRIDE
        if not (x & 1 or z & 3):
            shortened.append((x >> 2) | ((z >> 2) << STRIDE))
    generators = basis_of(shortened)
    assert len(generators) == 9
    assert all(not anticommutes(x, y) for x, y in combinations(generators, 2))
    assert min(map(weight, span(generators)[1:])) == 7
    return generators


def hyperplane(generators, normal):
    pivot = (normal & -normal).bit_length() - 1
    return [g ^ generators[pivot] if normal >> i & 1 else g
            for i, g in enumerate(generators) if i != pivot]


def free_logical_terms(stabilizers):
    """A nontrivial logical Pauli is free iff no representative has weight <= 6."""
    logical_basis = quotient_basis(stabilizers, 13)
    reps = np.array(span(logical_basis), dtype=np.uint64)
    stabs = np.array(span(stabilizers), dtype=np.uint64)
    cosets = reps[:, None] ^ stabs[None, :]
    weights = np.bitwise_count((cosets | (cosets >> STRIDE)) & LOW)
    low_counts = np.count_nonzero(weights <= 6, axis=1)
    assert low_counts[0] == 1
    return logical_basis, np.flatnonzero(low_counts == 0), low_counts


def flipping_character(labels, dimension):
    """Find a binary functional taking value one on every free label."""
    possible = np.arange(1 << dimension, dtype=np.int32)
    for label in labels:
        possible = possible[(np.bitwise_count(possible & int(label)) & 1) == 1]
        if not len(possible):
            return None
    return int(possible[0])


def main():
    seed = seed13()
    _, free, control = free_logical_terms(seed)
    assert free.size == 0 and len(control) == 256
    records = []
    for normal in range(1, 1 << len(seed)):
        generators = hyperplane(seed, normal)
        logical, labels, _ = free_logical_terms(generators)
        flip = flipping_character(labels, len(logical))
        representatives = span(logical)
        free = set(labels.tolist())
        commuting_triples = sum((x ^ y) in free and not anticommutes(representatives[x], representatives[y])
                                for x, y in combinations(free, 2)) // 3
        assert commuting_triples == 0
        records.append(dict(normal=normal, free=labels.tolist(), flip=flip,
                            commuting_triples=commuting_triples))
    print(json.dumps(dict(seed=seed, control_min_hits=int(min(control[1:])),
                          control_max_hits=int(max(control[1:])),
                          free_counts=dict(sorted(Counter(len(r["free"]) for r in records).items())),
                          flip_count=sum(r["flip"] is not None for r in records),
                          hyperplanes=records),separators=(",", ":")))


if __name__ == "__main__":
    main()
