"""Certify every subset spectrum on the graph-to-Dirac controlled-phase path."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import json

import numpy as np

HERE = Path(__file__).resolve().parent
# Five different points on the unit circle suffice for Laurent degree at most two.
POINTS = [(1, 0, 1), (-1, 0, 1), (0, 1, 1), (0, -1, 1), (3, 4, 5)]


def signature(signs, phase, cut):
    order = cut + tuple(i for i in range(8) if i not in cut)
    d = 4 ** len(cut)
    a,b = [tensor.transpose(order).reshape(d,-1) for tensor in (signs, phase)]
    # Integer Gram coefficients. The two disjoint amplitude classes are A,B;
    # M(z)=A+zB before normalization by 256.
    left, right = a * (1-b), a*b
    cross = left @ right.T
    base = left @ left.T + right @ right.T - np.eye(d, dtype=np.int64)*a.shape[1]
    even, odd = cross + cross.T, cross.T - cross
    if not (np.any(base) or np.any(even) or np.any(odd)):
        return "flat"
    if np.any(base+even):
        kind = "out"
    elif np.any(base-even):
        kind = "in"
    else:
        kind = "split"
    ident = np.eye(d, dtype=np.int64)
    for c,s,h in POINTS:
        # D rho-I = (X+iY)/den. These real matrices are integers.
        den = h*a.shape[1]
        x,y = h*base+c*even, s*odd
        xx,xy = x@x-y@y, x@y+y@x
        if kind == "split":
            assert np.array_equal(4*h*h*xx, 3*s*s*den*den*ident)
            assert not np.any(xy)
        else:
            m = h+c if kind=="out" else h-c  # t=m/(2h)
            assert np.array_equal(4*h*h*xx, 4*m*h*den*x+3*m*m*den*den*ident)
            assert np.array_equal(4*h*h*xy, 4*m*h*den*y)
    return kind


def classify():
    a,b = json.loads((HERE/"tie.json").read_text())["plane"]
    signs = np.load(HERE.parent/"oa1024/phase_recombination/graph-signs.npy").astype(np.int64)
    labels = np.arange(signs.size, dtype=np.uint32)
    phases = (np.bitwise_count(labels&a) & np.bitwise_count(labels&b) & 1).astype(np.int64)
    tensors = [v.reshape((4,)*8) for v in (signs, phases)]
    classes = {}
    for size in range(5):
        for cut in combinations(range(8), size):
            if size==4 and 0 not in cut:
                continue
            mask = sum(1<<i for i in cut)
            classes[mask] = classes[255^mask] = signature(*tensors, cut)
    assert len(classes)==256
    assert Counter(classes[m] for m in classes if m&1 and m.bit_count()==4)=={
        "flat":11,"split":22,"out":1,"in":1}
    assert classes[75]=="out" and classes[57]=="in"
    return classes


if __name__=="__main__":
    print(json.dumps(classify(), sort_keys=True, separators=(",",":")))
