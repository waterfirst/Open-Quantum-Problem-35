"""Test bond phases built from angular orbital intensities and spin signs on a cube."""
import json
import sys
from fractions import Fraction
from itertools import combinations, product
from math import lcm
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "four_copy_and_phases"))
from hadamard_phases import load_support


def bond_features(words, orbital, axis):
    vertices = np.array(list(product((-1,1), repeat=3)))
    bonds = []
    for i, j in combinations(range(8), 2):
        delta = vertices[i]-vertices[j]
        cos2 = Fraction(int(delta[axis]**2), int(delta @ delta))
        weight = cos2 if orbital == "p" else ((3*cos2-1)/2)**2
        bonds.append((i,j,(Fraction(1), weight, weight**2)))
    # Rescale each generator to integer eigenvalues without changing its continuous family.
    features = np.zeros((3,len(words)), dtype=np.int64)
    for channel in range(3):
        scale = lcm(*(bond[2][channel].denominator for bond in bonds))
        for i, j, weights in bonds:
            occupied = words[:,i]//2 + words[:,j]//2
            spin_product = 1-2*((words[:,i]^words[:,j]) & 1).astype(np.int64)
            features[channel] += (occupied==channel)*spin_product*int(scale*weights[channel])
        divisor = np.gcd.reduce(np.abs(features[channel]))
        if divisor:
            features[channel] //= divisor
    return features


def square_scores(real, imag, blocks):
    m, n = real[blocks], imag[blocks]
    mt, nt = m.swapaxes(-1,-2), n.swapaxes(-1,-2)
    gre = m@mt+n@nt-4*np.eye(4,dtype=np.int64)
    gim = n@mt-m@nt
    return (gre**2+gim**2).sum(axis=(1,2,3))


def run():
    words, signs, cuts, blocks = load_support()
    signs = signs.astype(np.int64)
    assert all(np.array_equal(np.sort(idx.ravel()), np.arange(1024)) for idx in blocks)
    baseline = Fraction(3,35)
    seed = 840425
    rng = np.random.default_rng(seed)
    results = []
    for orbital, axis in product(("p","d"), range(3)):
        features = bond_features(words, orbital, axis)
        unit = np.array([1,0,-1,0], dtype=np.int64)
        exact_best = None
        for angles in product(range(4), repeat=3):
            phase = np.asarray(angles) @ features
            scores = square_scores(signs*unit[phase%4], signs*unit[(phase-1)%4], blocks)
            loss = Fraction(int(scores.sum()), 35*4096)
            if exact_best is None or loss < exact_best[0]:
                exact_best = loss, angles
        # The optimizer works in smoother coordinates than the quarter-turn grid.
        normalized = features / np.maximum(1,np.max(np.abs(features),axis=1))[:,None]
        def evaluate(angles):
            state = signs*np.exp(1j*(angles @ normalized))
            mat = state[blocks]
            error = mat @ mat.conj().swapaxes(-1,-2)-4*np.eye(4)
            loss = float(np.vdot(error,error).real)/(35*4096)
            grad_terms = 4*(mat.conj()*(error@mat)).imag/(35*4096)
            grad = np.bincount(blocks.ravel(),weights=grad_terms.ravel(),minlength=len(words))
            return loss, normalized @ grad
        assert abs(evaluate(np.zeros(3))[0]-float(baseline)) < 1e-14
        direction = np.array([1.,2.,-1.])
        probe = np.array([.3,-.2,.5])
        deriv = (evaluate(probe+1e-6*direction)[0]-evaluate(probe-1e-6*direction)[0])/2e-6
        assert abs(deriv-evaluate(probe)[1]@direction) < 1e-8
        trials = []
        for width in (0.5,3.,12.,45.):
            start = rng.normal(size=3)*width
            opt = minimize(evaluate,start,method="L-BFGS-B",jac=True,
                           options={"ftol":1e-14,"gtol":1e-10,"maxiter":200})
            state = signs*np.exp(1j*(opt.x @ normalized))
            dense = np.zeros((4,)*8,dtype=complex)
            dense[tuple(words.T)] = state/32
            scores = []
            for cut in cuts:
                perm = cut+tuple(i for i in range(8) if i not in cut)
                mat = dense.transpose(perm).reshape(256,256)
                error = mat @ mat.conj().T-np.eye(256)/256
                scores.append(256*float(np.vdot(error,error).real))
            independent = float(np.mean(scores))
            assert abs(independent-opt.fun)<1e-12
            trials.append(dict(initial_angles=start.tolist(), angles=opt.x.tolist(),
                               loss=independent, iterations=int(opt.nit)))
        results.append(dict(orbital=orbital,axis="xyz"[axis],quarter_turn_settings=64,
                            best_exact_loss=str(exact_best[0]),best_quarter_turns=exact_best[1],
                            continuous_trials=trials))
    return dict(seed=seed,experiments=results)


if __name__ == "__main__":
    print(json.dumps(run(),indent=2))
