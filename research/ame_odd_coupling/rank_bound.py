"""Exact certificates for the arbitrary-spectrum LP in Pandya, Appendix F.2."""
from functools import reduce
from math import comb, gcd
import json

import numpy as np
from scipy.optimize import linprog
import sympy as sp


def constraints(n, rank):
    # Each integer row is a nonnegative affine form in a_{k+1},...,a_n.
    # Drop a_1,...,a_k and use a_0=1 for the constant column.
    indices = [0, *range(n // 2 + 1, n + 1)]
    den = 2 ** n
    a = sp.Matrix([[den * int(i == j) for j in indices] for i in range(n + 1)])
    b = sp.Matrix([[sum((-1)**t * 3**(i-t) * comb(j, t) * comb(n-j, i-t)
                        for t in range(max(0, i-(n-j)), min(i, j)+1))
                    for j in indices] for i in range(n + 1)])
    shadow = b * sp.diag(*[(-1)**j for j in indices])
    rows = {}

    def add(name, row):
        values = list(map(int, row))
        common = reduce(gcd, values, 0)
        if common and (any(values[1:]) or values[0] < 0):
            rows[name] = [x // common for x in values]

    for s in range(n+1):
        add(f"a{s}", a.row(s))
        add(f"shadow{s}", shadow.row(s))
        add(f"rank{s}", rank * b.row(s) - a.row(s))
        subsets = sp.Matrix([[comb(n-j, s-j) if j <= s else 0 for j in range(n+1)]])
        add(f"complement{s}", subsets * (rank * a - b))
        add(f"purity{s}", comb(n,s)*2**s*a.row(0) - subsets * a)
    add("global_purity", a.row(0) - b.row(0))
    return rows


def find_certificate(n, rank):
    rows = constraints(n, rank)
    names = list(rows)
    exact = sp.Matrix(list(rows.values()))
    matrix = np.array(exact, dtype=float)
    scale = np.array([1, *([1000] * (exact.cols - 1))])
    matrix *= scale
    matrix /= np.abs(matrix).max(axis=1)[:, None]
    primal = linprog(np.zeros(exact.cols-1), A_ub=-matrix[:, 1:], b_ub=matrix[:, 0],
                     bounds=(None,None), method="highs-ds")
    if primal.success:
        slacks = matrix[:, 0] + matrix[:, 1:] @ primal.x
        selected, active = [], sp.zeros(0, exact.cols - 1)
        for i in np.argsort(np.abs(slacks)):
            trial = active.col_join(exact[i, 1:])
            if trial.rank() > active.rows:
                selected.append(int(i))
                active = trial
            if active.rows == exact.cols - 1:
                break
        rhs = -exact[selected, [0]]
        point = sp.Matrix([1]).col_join(active.inv() * rhs)
        assert min(exact * point) >= 0
        return dict(rank=rank, feasible=True, enumerators=[str(v) for v in point[1:]])
    dual = linprog(matrix[:,0], A_eq=np.vstack([matrix[:,1:].T, np.ones(len(names))]),
                   b_eq=np.r_[np.zeros(exact.cols - 1), 1], method="highs-ds")
    assert dual.success and dual.fun < 0
    support = np.flatnonzero(dual.x > 1e-9).tolist()
    kernel = exact[support, 1:].T.nullspace()
    assert len(kernel) == 1
    coeff = kernel[0] / kernel[0][0]
    coeff *= sp.ilcm(*[v.q for v in coeff])
    coeff /= sp.igcd(*map(int, coeff))
    assert min(coeff) > 0
    result = coeff.T * exact[support, :]
    assert result[0] < 0 and all(v == 0 for v in result[1:])
    return dict(rank=rank, feasible=False, multipliers={names[i]: int(v) for i,v in zip(support,coeff)},
                contradiction=int(result[0]))


def boundary(n, high):
    lo, hi = 0, high
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if find_certificate(n, mid)["feasible"]:
            hi = mid
        else:
            lo = mid
    return dict(n=n, excluded=find_certificate(n, lo), first_feasible=find_certificate(n, hi))


def main():
    # Controls from Proposition II.7 on both sides of each rank boundary.
    for n, first in [(9,4), (13,9), (15,8), (17,23)]:
        assert not find_certificate(n, first-1)["feasible"]
        assert find_certificate(n, first)["feasible"]
    print(json.dumps(boundary(19, 128), indent=2))


if __name__ == "__main__":
    main()
