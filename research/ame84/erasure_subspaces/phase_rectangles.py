"""Measure phase rectangles in the parity basis of a single-defect eight-ququart state."""
import argparse
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np


def complement(sites):
    return tuple(i for i in range(8) if i not in sites)


def cut_matrix(tensor, sites):
    return tensor.transpose(sites + complement(sites)).reshape(256, 256)


def exceptional_cut(tensor):
    result = []
    for other in combinations(range(1, 8), 3):
        cut = (0,) + other
        matrix = cut_matrix(tensor, cut)
        residual = matrix @ matrix.conj().T - np.eye(256)/256
        result.append((256 * np.vdot(residual, residual).real, cut))
    result.sort(reverse=True)
    if abs(result[0][0]-3) > 1e-6 or result[1][0] > 1e-6:
        raise ValueError("Expected one cut with penalty 3 and 34 near-zero cuts")
    return result[0][1]


def local_basis(marginal, site, rng):
    order = (site, site+4)
    flat = marginal.transpose(order + complement(order)).reshape(16, -1)
    metric = flat @ flat.conj().T
    spectrum = np.linalg.eigvalsh(metric)
    if np.max(np.abs(spectrum[-4:] - 1/256)) > 1e-8 or spectrum[-5] > 1e-10:
        raise ValueError("Single-site operator space does not have the expected spectrum")
    for _ in range(8):
        probe = rng.normal(size=(4, 4)) + 1j*rng.normal(size=(4, 4))
        probe += probe.conj().T.copy()
        image = (metric @ probe.ravel()).reshape(4,4)
        eig, u = np.linalg.eigh((image+image.conj().T)/2)
        if np.min(np.diff(eig)) < 1e-5:
            continue
        projectors = np.stack([np.outer(col, col.conj()).ravel() for col in u.T], axis=1)
        off = flat - projectors @ (projectors.conj().T @ flat)
        if np.linalg.norm(off) < 1e-7:
            return u
    raise ValueError("Could not identify a diagonal four-dimensional operator space")


def parity_rows(mask):
    words = np.array(list(product(range(4), repeat=4)))[mask]
    if len(words) != 64 or len(np.unique(words[:, :3], axis=0)) != 64:
        raise ValueError("Expected the support to be the graph of a parity check")
    table = np.empty((4,4,4), dtype=int)
    table[tuple(words[:, :3].T)] = words[:,3]
    c = table[0,0,0]
    maps = (table[:,0,0]^c, table[0,:,0]^c, table[0,0,:]^c, np.arange(4)^c)
    if any(len(set(mapping)) != 4 for mapping in maps):
        raise ValueError("Site labels did not give bijections")
    labels = np.column_stack([mapping[words[:,i]] for i, mapping in enumerate(maps)])
    if np.any(np.bitwise_xor.reduce(labels, axis=1)):
        raise ValueError("Support failed the four-site binary parity relation")
    return np.flatnonzero(mask)[np.argsort(labels[:,0]*16 + labels[:,1]*4 + labels[:,2])]


def canonical_block(state, seed):
    if state.size != 4**8 or not np.isfinite(state).all() or not np.linalg.norm(state):
        raise ValueError("Expected one finite nonzero eight-ququart state vector")
    tensor = (state / np.linalg.norm(state)).reshape((4,)*8)
    cut = exceptional_cut(tensor)
    bases = [None]*8
    rng = np.random.default_rng(seed)
    for half in (cut, complement(cut)):
        matrix = cut_matrix(tensor, half)
        marginal = (matrix @ matrix.conj().T).reshape((4,)*8)
        for i, site in enumerate(half):
            bases[site] = local_basis(marginal, i, rng)
    for site, u in enumerate(bases):
        tensor = np.moveaxis(np.tensordot(u.conj().T, tensor, axes=(1,site)), 0, site)
    matrix = cut_matrix(tensor, cut)
    rows = parity_rows(abs(matrix).max(axis=1) > 1e-5)
    cols = parity_rows(abs(matrix).max(axis=0) > 1e-5)
    block = matrix[np.ix_(rows, cols)]
    outside = matrix.copy()
    outside[np.ix_(rows, cols)] = 0
    if np.max(np.abs(np.abs(block)-1/64)) > 1e-7 or np.linalg.norm(outside) > 1e-6:
        raise ValueError("Expected flat modulus on the parity support")
    return cut, block/abs(block), float(np.linalg.norm(outside))


def half_signature(phases):
    indices = np.arange(64)
    positive = 0
    worst = 0.
    for j in (1,2,3):
        first = {0,j}
        signs = []
        for symbol in (1,2,3):
            # Digits 0,1,2 address the row. Digit 3 is set by parity.
            def shift(pair):
                return sum(symbol << (4-2*i) for i in pair if i < 3)
            u, v = shift(first), shift(set(range(4))-first)
            rectangle = (phases * phases[indices^u^v] *
                         phases[indices^u].conj() * phases[indices^v].conj())
            sign = 1 if rectangle.flat[0].real >= 0 else -1
            worst = max(worst, float(np.max(abs(rectangle-sign))))
            signs.append(sign)
        if len(set(signs)) != 1 or worst > 1e-5:
            raise ValueError("Rectangle phases are outside the discrete signature family")
        positive += int(signs[0] == 1)
    return positive, worst


def signature(state, seed=31):
    cut, phases, outside = canonical_block(state, seed)
    halves = [half_signature(h) for h in (phases, phases.T)]
    return dict(cut=[i+1 for i in cut], counts=sorted(x for x,_ in halves),
                max_phase_residual=max(e for _,e in halves), outside_norm=outside)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("state", type=Path)
    parser.add_argument("--seed", type=int, default=31)
    args = parser.parse_args()
    print(json.dumps(signature(np.load(args.state, allow_pickle=False), args.seed), indent=2))
