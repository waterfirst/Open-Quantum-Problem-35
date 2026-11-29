"""Enumerate projective eight-column GF(4) checks with dual distance at least 5."""
from collections import Counter
from itertools import combinations, product
import json
from math import comb
from pathlib import Path

MUL = ((0,0,0,0),(0,1,2,3),(0,2,3,1),(0,3,1,2))


def normalize(v):
    first = next(x for x in v if x)
    inverse = (0,1,3,2)[first]
    return tuple(MUL[x][inverse] for x in v)


def classify():
    points = sorted({normalize(v) for v in product(range(4), repeat=3) if any(v)})
    def mask(indices):
        return sum(1 << i for i in indices)

    lines = [mask(i for i,(x,y,z) in enumerate(points)
                  if MUL[a][x]^MUL[b][y]^MUL[c][z] == 0) for a,b,c in points]
    assert len(set(lines)) == 21 and all(l.bit_count() == 5 for l in lines)
    valid = set()
    for cols in combinations(range(21),8):
        s = mask(cols)
        if all((s & l).bit_count() <= 3 for l in lines):
            valid.add(s)
    # Invertible linear transformations and the field automorphism preserve the code
    # up to relabelings of parties and symbols. Gaussian elimination generates GL.
    maps = [lambda x,y,z:(y,x,z), lambda x,y,z:(x,z,y),
            lambda x,y,z:(MUL[2][x],y,z), lambda x,y,z:(x^y,y,z),
            lambda x,y,z:(MUL[x][x],MUL[y][y],MUL[z][z])]
    permutations = [[points.index(normalize(transform(*p))) for p in points] for transform in maps]
    assert all(sorted(p) == list(range(21)) for p in permutations)
    project = Path(__file__).resolve().parents[1]
    H = json.loads((project/'oa1024/result.json').read_text())['H']
    original = mask(points.index(normalize(v)) for v in zip(*H))
    remaining = valid.copy()
    records = []
    while remaining:
        representative = original if original in remaining else min(remaining)
        orbit = {representative}
        queue = [representative]
        while queue:
            s = queue.pop()
            take = [i for i in range(21) if s & (1<<i)]
            for p in permutations:
                nxt = mask(p[i] for i in take)
                if nxt not in orbit:
                    assert nxt in remaining
                    orbit.add(nxt)
                    queue.append(nxt)
        remaining -= orbit
        records.append(dict(size=len(orbit),original=original in orbit,
                            representative=[points[i] for i in range(21) if representative & (1<<i)],
                            line_intersections=dict(Counter((representative & l).bit_count() for l in lines))))
    return dict(point_sets_checked=comb(21,8), eligible=len(valid), orbits=records)


if __name__ == '__main__':
    print(json.dumps(classify(),indent=2))
