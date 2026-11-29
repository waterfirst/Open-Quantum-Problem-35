"""Recompute balanced-cut spectra and loss exactly from the two published states."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path

import numpy as np


DATA = Path(__file__).resolve().parent / "research" / "ame84"
OA = DATA / "oa1024"
PHASES = OA / "phase_recombination"
DIM = 256


def check(condition, message):
    if not condition:
        raise ValueError(message)


def cut_spectra(integer_amplitudes):
    tensor = np.asarray(integer_amplitudes, dtype=np.int64).reshape((4,) * 8)
    norm_squared = int(np.sum(tensor * tensor))
    check(norm_squared > 0, "zero vector")
    spectra = {}
    identity = np.eye(DIM, dtype=np.int64)
    for rest in combinations(range(1, 8), 3):
        cut = (0,) + rest
        other = tuple(i for i in range(8) if i not in cut)
        matrix = np.ascontiguousarray(tensor.transpose(cut + other).reshape(DIM, DIM))
        gram = matrix @ matrix.T
        purity = Fraction(int(np.sum(gram * gram)), norm_squared**2)
        # When G² = kG, the nonzero eigenvalues of G all equal k.
        # Exact rank follows from Tr(G) = norm_squared.
        if np.array_equal(DIM * gram, norm_squared * identity):
            rank = DIM
        else:
            k = purity * norm_squared
            check(k.denominator == 1 and np.array_equal(gram @ gram, k.numerator * gram),
                  f"unexpected non-flat spectrum on {cut}")
            rank = Fraction(norm_squared, k)
            check(rank.denominator == 1, f"invalid rank on {cut}")
        spectra[tuple(i + 1 for i in cut)] = (int(rank), purity)
    return spectra


def loss(spectra):
    return DIM * sum(purity for _, purity in spectra.values()) / len(spectra) - 1


def main():
    graph = np.load(PHASES / "graph-signs.npy", allow_pickle=False)
    words = np.load(OA / "support.npy", allow_pickle=False)
    signs = np.load(PHASES / "quadratic-signs.npy", allow_pickle=False)
    check(graph.shape == (65536,) and np.all(np.abs(graph) == 1), "invalid graph signs")
    check(words.shape == (1024, 8) and np.all((0 <= words) & (words < 4)), "invalid OA")
    check(signs.shape == (1024,) and np.all(np.abs(signs) == 1), "invalid sparse signs")
    labels = words[:, :5] @ np.array([256, 64, 16, 4, 1])
    check(np.array_equal(np.sort(labels), np.arange(1024)), "invalid information set")
    sparse = np.zeros((4,) * 8, dtype=np.int64)
    sparse[tuple(words[np.argsort(labels)].T)] = signs

    spectra = cut_spectra(graph)
    check(spectra == cut_spectra(sparse), "sparse and graph spectra disagree")
    failed = {cut: value for cut, value in spectra.items() if value[0] < DIM}
    check(failed == {(1, 2, 4, 7): (64, Fraction(1, 64))}, "unexpected failing cut")
    check(loss(spectra) == Fraction(3, 35), "new candidate loss mismatch")

    rows = json.loads((DATA / "polarization" / "result.json").read_text())["rows"]
    check(len(rows) == 16, "invalid baseline graph")
    bits = np.indices((2,) * 16, dtype=np.int8).reshape(16, -1)
    exponent = np.zeros(bits.shape[1], dtype=np.int8)
    for i, j in combinations(range(16), 2):
        if (rows[i] >> j) & 1:
            exponent ^= bits[i] & bits[j]
    baseline = cut_spectra(1 - 2 * exponent)
    check(Counter(rank for rank, _ in baseline.values()) == {256: 27, 128: 8},
          "baseline spectrum mismatch")
    check(loss(baseline) == Fraction(8, 35), "baseline loss mismatch")
    print("Earlier graph: 27/35 ideal cuts, loss =", loss(baseline))
    print("New candidate (sparse and graph): 34/35 ideal cuts, loss =", loss(spectra))
    print("Cut 1247 | 3568: 64 eigenvalues of 1/64 and 192 zeros")
    print("Relative decrease in loss =", 1 - loss(spectra) / loss(baseline))


if __name__ == "__main__":
    main()
