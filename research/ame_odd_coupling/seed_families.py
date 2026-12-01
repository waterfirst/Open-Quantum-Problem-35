"""Build the 21-, 23- and 31-qubit seeds and enumerate all their stabilizers."""
from collections import Counter
from itertools import combinations
import json

from search import LOW, STRIDE, anticommutes, basis_of, span, weight


def extended_qr29():
    # 1 and w map to X and Z. A cyclic shift of w + sum_{j in QR} x^j,
    # with parity w at infinity, and its scalar multiple by w generate the code.
    squares = {x*x % 29 for x in range(1, 29)}
    rows = []
    for shift in range(29):
        x = sum(1 << ((j + shift) % 29) for j in squares)
        z = (1 << shift) | (1 << 29)
        rows.extend([x | (z << STRIDE), z | ((x ^ z) << STRIDE)])
    basis = basis_of(rows)
    assert len(basis) == 30
    assert all(not anticommutes(a, b) for a, b in combinations(basis, 2))
    return basis


def constrain_zero(basis, bit):
    pivot = next((row for row in basis if (row >> bit) & 1), None)
    if pivot is None:
        return basis
    return [row ^ pivot if (row >> bit) & 1 else row for row in basis if row != pivot]


def reduced_seed(n, measured):
    # Trace sites n+measured .. 29. On sites n .. n+measured-1 retain
    # only I or Z, as in a Z=+1 postselection. Then remove all those sites.
    basis = extended_qr29()
    for site in range(n, 30):
        basis = constrain_zero(basis, site)
        if site >= n + measured:
            basis = constrain_zero(basis, STRIDE + site)
    keep = (1 << n) - 1
    return basis_of(row & (keep | (keep << STRIDE)) for row in basis)


def simplex_seed(m):
    n = (1 << m) - 1
    if n > STRIDE:
        raise ValueError("The packed representation holds at most 32 sites")
    rows = [sum(((site >> j) & 1) << (site-1) for site in range(1, n+1))
            for j in range(m)]
    return rows + [row << STRIDE for row in rows]


def certificate(n, basis):
    assert all((row & LOW).bit_length() <= n and (row >> STRIDE).bit_length() <= n
               for row in basis)
    assert len(basis_of(basis)) == len(basis)
    assert all(not anticommutes(a, b) for a, b in combinations(basis, 2))
    histogram = Counter(map(weight, span(basis)))
    assert histogram[0] == 1 and sum(histogram.values()) == 2**len(basis)
    minimum = min(k for k in histogram if k)
    assert minimum > n // 2
    return dict(n=n, generators=basis, binary_dimension=len(basis),
                minimum_weight=minimum, weight_histogram=dict(sorted(histogram.items())),
                rank=2**(n-len(basis)))


if __name__ == "__main__":
    seeds = [certificate(21, reduced_seed(21, 1)), certificate(23, reduced_seed(23, 0)),
             certificate(31, simplex_seed(5))]
    assert [(s["minimum_weight"], s["rank"]) for s in seeds] == [
        (11, 256), (12, 128), (16, 2**21)]
    print(json.dumps(seeds, indent=2))
