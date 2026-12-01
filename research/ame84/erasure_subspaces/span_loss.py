"""Bound the 35-cut loss on the full complex projective line through two states."""
import argparse
from itertools import combinations
import json

import numpy as np
from phase_rectangles import cut_matrix


def span_loss(first, second):
    u = np.asarray(first, dtype=complex).reshape(-1)
    v = np.asarray(second, dtype=complex).reshape(-1)
    if u.size != 4**8 or v.size != u.size:
        raise ValueError("Expected two eight-ququart vectors")
    u = u/np.linalg.norm(u)
    v = v - u*np.vdot(u, v)
    if np.linalg.norm(v) <= 1e-12*np.linalg.norm(second):
        raise ValueError("The two vectors must be independent")
    v = v/np.linalg.norm(v)
    gram = np.zeros((4,4))
    for tail in combinations(range(1, 8), 3):
        cut = (0,)+tail
        a,b = [cut_matrix(s.reshape((4,)*8), cut) for s in (u,v)]
        aa, bb, ab = a@a.conj().T, b@b.conj().T, a@b.conj().T
        matrices = np.array([(aa+bb)/2-np.eye(256)/256, (ab+ab.conj().T)/2,
                             (ab-ab.conj().T)/(2j), (aa-bb)/2]).reshape(4,-1)
        gram += (matrices.conj() @ matrices.T).real*256/35
    # L(s) = c + 2*g.s + s^T H s on |s|=1. Compare with the north pole z.
    h,g = gram[1:,1:], gram[0,1:]
    z = np.array([0.,0.,1.])
    pole_loss = gram[0,0] + 2*g@z + z@h@z
    lam = z@(h@z+g)
    curvature = np.linalg.eigvalsh(h-lam*np.eye(3))[0]
    gradient = np.linalg.norm(h@z+g-lam*z)
    # Expansion about z and |s-z| <= 2 yield a lower bound even when
    # this direction has a nonzero gradient or negative curvature.
    lower = pole_loss + 4*min(0.,curvature) - 4*gradient
    return dict(first_state_loss=float(pole_loss), span_lower_estimate=float(lower),
                minimum_shifted_curvature=float(curvature), stationarity_residual=float(gradient))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first")
    parser.add_argument("second")
    args = parser.parse_args()
    print(json.dumps(span_loss(*(np.load(f, allow_pickle=False) for f in
                                 (args.first, args.second))), indent=2))
