"""Exact Fourier positivity test for the V4^8 subgroup acting on four copies."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations_with_replacement
import json
from math import factorial, prod


def profiles(n):
    for word in combinations_with_replacement(range(4), n):
        yield tuple(word.count(k) for k in range(4))


def fourier_row(chars):
    """Histogram coefficients in the unnormalized Fourier eigenvalue."""
    poly = {(0, 0, 0, 0): 1}
    for chi, multiplicity in enumerate(chars):
        for _ in range(multiplicity):
            next_poly = defaultdict(int)
            for counts, coeff in poly.items():
                for g in range(4):
                    powers = list(counts)
                    powers[g] += 1
                    next_poly[tuple(powers)] += (-1)**((chi & g).bit_count()) * coeff
            poly = next_poly
    grouped = defaultdict(int)
    for key, value in poly.items():
        grouped[tuple(sorted(key, reverse=True))] += value
    return grouped


def inspect(n=8, d=4):
    all_profiles = list(profiles(n))
    shapes = sorted(set(tuple(sorted(row, reverse=True)) for row in all_profiles))
    fixed = {s: Fraction(1, d**(2*(n-s[0]))) for s in shapes if n-s[0] <= n//2}
    unknown = [s for s in shapes if s not in fixed]
    rows, offsets = [], []
    for profile in all_profiles:
        coeff = fourier_row(profile)
        rows.append([coeff.get(s, 0) for s in unknown])
        offsets.append(sum(coeff.get(s, 0)*v for s, v in fixed.items()))
    # Try an explicitly rational completion first. Otherwise reconstruct a solver vertex.
    values = [Fraction(0)]*len(unknown)
    def eigenvalues(candidate):
        return [b + sum(c*v for c, v in zip(a, candidate)) for a, b in zip(rows, offsets)]
    eig = eigenvalues(values)
    if min(eig) < 0:
        import numpy as np
        import sympy as sp
        from scipy.optimize import linprog
        a = np.array(rows, dtype=float)
        b = np.array(offsets, dtype=float)
        opt = linprog(np.arange(1, len(unknown)+1), A_ub=-a, b_ub=b,
                      bounds=[(None,None)]*len(unknown), method='highs')
        if not opt.success:
            raise ValueError(opt.message)
        active = np.flatnonzero(np.abs(a@opt.x+b) < 1e-8)
        mat = sp.Matrix([rows[i] for i in active])
        indices = mat.T.rref()[1]
        if len(indices) != len(unknown):
            raise ValueError("vertex is not determined")
        targets = sp.Matrix([-offsets[active[i]] for i in indices])
        values = [Fraction(x) for x in mat[list(indices),:].inv()*targets]
        eig = eigenvalues(values)
    assert min(eig) >= 0
    multiplicities = [factorial(n)//prod(factorial(x) for x in p) for p in all_profiles]
    assert sum(v*m for v,m in zip(eig,multiplicities)) == 4**n
    return dict(gram_dimension=4**n, fourier_profiles=len(all_profiles),
                known_moment_profiles=len(fixed), free_moment_profiles=len(unknown),
                rational_completion={str(k): str(v) for k,v in zip(unknown, values)},
                minimum_eigenvalue=str(min(eig)),
                positive_eigenvalues=sum(m for v,m in zip(eig,multiplicities) if v>0),
                normalized_trace="1", scope="commuting double transpositions on four copies")


if __name__ == "__main__":
    print(json.dumps(inspect(), indent=2))
