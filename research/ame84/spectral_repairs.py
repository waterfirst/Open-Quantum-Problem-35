"""Construct closest states repairing one cut by changing signs on the same OA."""
from fractions import Fraction
from itertools import permutations
import json
from pathlib import Path

import numpy as np


def main():
    root = Path(__file__).resolve().parent / "oa1024"
    words = np.load(root / "support.npy")
    ordered_signs = np.load(root / "phase_recombination/quadratic-signs.npy")
    labels = words[:,:5] @ np.array([256,64,16,4,1])
    assert np.array_equal(np.sort(labels),np.arange(1024))
    signs = ordered_signs[labels]
    data = json.loads((root / "result.json").read_text())["cuts"]
    blocks = np.asarray([row["phase_blocks"] for row in data])
    bad = next(i for i,row in enumerate(data) if row["A"] == [1,2,4,7])
    indices = blocks[bad]
    assert np.array_equal(np.sort(indices.ravel()),np.arange(1024))
    assert np.all(signs[indices] == signs[indices][:,:,:1]*signs[indices][:,:1,:]*signs[indices][:,:1,:1])
    records = []
    for perm in permutations(range(4)):
        repaired = signs.copy()
        repaired[indices[:,np.arange(4),perm]] *= -1
        overlap = Fraction(int(signs @ repaired),1024)
        assert overlap == Fraction(1,2)
        matrices = repaired[blocks]
        grams = matrices @ matrices.swapaxes(-1,-2)
        assert np.all(grams[bad] == 4*np.eye(4,dtype=int))
        sums = np.square(grams).sum(axis=(1,2,3))
        scores = [Fraction(int(s),4096)-1 for s in sums]
        records.append(dict(permutation=perm, exact_cuts=scores.count(0),loss=str(sum(scores)/35)))
    return dict(tested=len(records),fidelity_of_every_repair="1/4",
                best=min(records,key=lambda r:Fraction(r["loss"])),results=records)


if __name__ == "__main__":
    print(json.dumps(main(),indent=2))
