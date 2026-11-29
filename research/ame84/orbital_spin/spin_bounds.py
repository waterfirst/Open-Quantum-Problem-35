"""Exact lower bounds for site entanglement loss at fixed total electron spin."""
from fractions import Fraction
from itertools import combinations
import json
from math import prod
import numpy as np


def spin_squared():
    bits = np.arange(256)
    identity = np.eye(256, dtype=np.int64)
    casimir = -8 * identity
    for i, j in combinations(range(8), 2):
        different = ((bits >> i) ^ (bits >> j)) & 1
        swapped = bits ^ ((1 << i | 1 << j) * different)
        casimir[bits, swapped] += 1
    return casimir


def verify():
    casimir = spin_squared()
    identity = np.eye(256, dtype=np.int64)
    eigenvalues = [s * (s + 1) for s in range(5)]
    mult = (2, 3, 1)
    rows = []
    for s, value in enumerate(eigenvalues):
        weights = [mj * sum(mk for k, mk in enumerate(mult) if abs(j-k) <= s <= j+k)
                   for j, mj in enumerate(mult)]
        probabilities = [Fraction(w, sum(weights)) for w in weights]
        bound = 16 * sum(p*p / (mj * (2*j+1))
                         for j, (p, mj) in enumerate(zip(probabilities, mult))) - 1

        others = [v for v in eigenvalues if v != value]
        denominator = prod(value-v for v in others)
        numerator = identity.copy()
        for v in others:
            numerator = numerator @ (casimir - v * identity)
        assert np.array_equal(numerator @ numerator, denominator * numerator)
        assert np.array_equal(casimir @ numerator, value * numerator)
        trace = int(numerator.trace())
        assert trace == denominator * (2*s+1) * sum(weights)
        marginal = np.trace(numerator.reshape(16,16,16,16), axis1=1, axis2=3)
        direct = 16*Fraction(sum(int(x)**2 for x in marginal.flat), trace**2)-1
        assert direct == bound
        rows.append(dict(spin=s, sector_dimension=trace//denominator,
                         four_spin_probabilities=list(map(str, probabilities)),
                         loss_lower_bound=str(bound)))
    moments = [Fraction(int(m.trace()), 256) for m in (casimir, casimir @ casimir)]
    assert moments == [6,57]
    return dict(spin_casimir_moments_at_AME=list(map(str,moments)), fixed_spin=rows)


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
