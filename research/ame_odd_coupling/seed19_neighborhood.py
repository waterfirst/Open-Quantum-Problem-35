"""Test logical Pauli cosets on the isolated seed and all its index-two subgroups."""
from collections import Counter
from itertools import combinations
import json

import numpy as np

from rank13_search import flipping_character, hyperplane
from search import LOW, STRIDE, anticommutes, quotient_basis, seed18, span


def logical_minima(checks):
    reps = np.asarray(span(quotient_basis(checks, 18)), dtype=np.uint64)
    group = np.asarray(span(checks), dtype=np.uint64)
    minima = np.empty(len(reps), dtype=np.uint8)
    for offset in range(0, len(reps), 64):
        block = reps[offset:offset+64, None] ^ group
        weights = np.bitwise_count((block | (block >> STRIDE)) & LOW)
        minima[offset:offset+len(block)] = weights.min(axis=1)
    assert minima[0] == 0 and np.all(minima[1:] > 0)
    return reps, minima


def normal_orbit(normal):
    # Dual actions of the simultaneous six-cycle and multiplication by w.
    # On each pair (g,wg), multiplication permutes g,wg,g+wg cyclically.
    orbit = set()
    for _ in range(6):
        first, second = normal & 0x555, (normal >> 1) & 0x555
        orbit.update([normal, second | ((first ^ second) << 1),
                      (first ^ second) | (first << 1)])
        normal = ((normal << 2) & 4095) | (normal >> 10)
    return orbit


def two_new_checks(reps, minima):
    good = set(map(int, np.flatnonzero(minima >= 9)))
    for a, b in combinations(sorted(good), 2):
        if a ^ b not in good:
            continue
        if anticommutes(int(reps[a]), int(reps[b])):
            return True  # X,Z on the appended qubit.
        if max(minima[a], minima[b], minima[a ^ b]) >= 10:
            return True  # I on that coset, the same Pauli on the other two.
    return False


def main():
    checks = seed18()
    _, original = logical_minima(checks)
    histogram = Counter(map(int, original[1:]))
    assert max(histogram) == 8
    covered = set()
    summary = Counter()
    for normal in range(1, 4096):
        if normal in covered:
            continue
        orbit = normal_orbit(normal)
        assert not covered.intersection(orbit)
        covered.update(orbit)
        reps, minima = logical_minima(hyperplane(checks, normal))
        free = np.flatnonzero(minima >= 9)
        has_flip = flipping_character(free, 14) is not None
        summary["orbits"] += 1
        summary["hyperplanes_with_two_new_checks"] += len(orbit) * two_new_checks(reps, minima)
        summary["hyperplanes_with_spectral_pairing"] += len(orbit) * has_flip
    assert covered == set(range(1,4096))
    return dict(nonidentity_logical_minimum_weights=dict(sorted(histogram.items())),
                checked_hyperplanes=len(covered), **summary)


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
