"""Replay rank19-lp.json in standard-library rational arithmetic, without a solver."""
from fractions import Fraction
from functools import reduce
from math import comb, gcd
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
N = 19
WEIGHTS = [0, *range(10, 20)]


def multiply_linear(poly, a, b):
    values = [0] * (len(poly) + 1)
    for i, value in enumerate(poly):
        values[i] += a * value
        values[i + 1] += b * value
    return values


def evaluate(a, rank):
    b, shadow = [0]*20, [0]*20
    for j, amplitude in enumerate(a):
        poly = [1]
        for _ in range(N - j):
            poly = multiply_linear(poly, 1, 3)
        for _ in range(j):
            poly = multiply_linear(poly, 1, -1)
        for s, term in enumerate(poly):
            contribution = Fraction(term, 2**N) * amplitude
            b[s] += contribution
            shadow[s] += (-1)**j * contribution
    values = {}
    for s in range(N + 1):
        weights = [comb(N-j, s-j) for j in range(s+1)]
        reduced_a = sum(w*x for w,x in zip(weights, a))
        reduced_b = sum(w*x for w,x in zip(weights, b))
        values.update({f"a{s}": a[s], f"shadow{s}": shadow[s], f"rank{s}": rank*b[s]-a[s],
                       f"complement{s}": rank*reduced_a-reduced_b,
                       f"purity{s}": comb(N,s)*2**s*a[0]-reduced_a})
    values["global_purity"] = a[0]-b[0]
    return values


def check():
    certificate = json.loads((ROOT / "rank19-lp.json").read_text())
    assert certificate["n"] == N
    excluded, feasible = certificate["excluded"], certificate["first_feasible"]
    basis = [evaluate([int(j == i) for j in range(N+1)], excluded["rank"]) for i in WEIGHTS]
    identity = [0]*len(WEIGHTS)
    for name, coefficient in excluded["multipliers"].items():
        assert coefficient > 0
        entries = [v[name]*2**N for v in basis]
        assert all(int(e) == e for e in entries)
        entries = list(map(int, entries))
        common = reduce(gcd, entries)
        for i, e in enumerate(entries):
            identity[i] += coefficient * (e//common)
    assert identity == [excluded["contradiction"]] + [0]*10 and identity[0] < 0
    point = [1] + [0]*9 + list(map(Fraction, feasible["enumerators"]))
    assert len(point) == 20 and min(evaluate(point, feasible["rank"]).values()) >= 0
    seed = json.loads((ROOT / "result.json").read_text())
    counts = [seed["weight_histogram"].get(str(i), 0) for i in range(N+1)]
    assert min(evaluate(counts, seed["branch_count"]).values()) >= 0
    assert excluded["rank"] + 1 == feasible["rank"] == 19
    print("Exact identity:", identity, "\nVerified feasible enumerators at ranks 19 and 128.")


if __name__ == "__main__":
    check()
