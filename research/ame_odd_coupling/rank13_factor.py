"""Finite searches over general complex rank-13 factors on 64-dimensional codes."""
import argparse
import json
from math import comb

import numpy as np
from scipy.optimize import minimize

from rank13_search import hyperplane, seed13
from search import LOW, STRIDE, anticommutes, quotient_basis, span


def logical_axes(checks):
    remaining = quotient_basis(checks, 13)
    xs, zs = [], []
    while remaining:
        x = remaining.pop(0)
        z = next(p for p in remaining if anticommutes(x, p))
        remaining.remove(z)
        xs.append(x)
        zs.append(z)
        remaining = [p ^ (x if anticommutes(p, z) else 0) ^ (z if anticommutes(p, x) else 0)
                     for p in remaining]
    return xs + zs


def cut_weights(checks):
    axes = logical_axes(checks)
    d = 1 << (len(axes) // 2)
    reps = np.array(span(axes), dtype=np.uint64)
    cosets = reps[:, None] ^ np.array(span(checks), dtype=np.uint64)
    weights = np.bitwise_count((cosets | (cosets >> STRIDE)) & LOW)
    multiplicity = np.array([comb(13 - w, 6 - w) if 1 <= w <= 6 else 0 for w in range(14)])
    coeff = multiplicity[weights].sum(axis=1)
    assert coeff[0] == 0
    return coeff.reshape(d, d).T


class CutLoss:
    def __init__(self, weights, rank):
        self.weights = weights / comb(13, 6)
        self.dimension = weights.shape[0]
        self.rank = rank
        labels = np.arange(self.dimension)
        self.cols = labels[None, :]
        self.rows = labels[:, None] ^ self.cols
        self.walsh = 1.0 - 2.0 * (np.bitwise_count(labels[:, None] & self.cols) % 2)

    def __call__(self, flat):
        factor = flat.view(np.complex128).reshape(self.dimension, self.rank)
        norm = np.linalg.norm(factor)
        unit = factor / norm
        rho = unit @ unit.conj().T
        moments = rho[self.rows, self.cols] @ self.walsh
        weighted = self.weights * moments
        loss = np.vdot(moments, weighted).real
        matrix_grad = np.empty_like(rho)
        matrix_grad[self.rows, self.cols] = 2 * (weighted @ self.walsh)
        grad = (matrix_grad + matrix_grad.conj().T) @ unit
        grad = (grad - unit * np.vdot(unit, grad).real) / norm
        return float(loss), np.ascontiguousarray(grad).view(np.float64).ravel()

    def direct_loss(self, flat):
        # Check every logical Pauli independently, with explicit Hermitian phases.
        factor = flat.view(np.complex128).reshape(self.dimension, self.rank)
        factor = factor / np.linalg.norm(factor)
        rho = factor @ factor.conj().T
        labels = np.arange(self.dimension)
        loss = 0.0
        for x, z in np.argwhere(self.weights):
            phase = 1j ** ((int(x) & int(z)).bit_count())
            moment = phase * np.dot(self.walsh[z], rho[labels, labels ^ x])
            assert abs(moment.imag) < 1e-12
            loss += self.weights[x, z] * moment.real ** 2
        return float(loss)


def main(best_path):
    seed = seed13()
    # Normal 283 was the only rank-32 enlargement without a sign-flip certificate.
    parent = hyperplane(seed, 283)
    results = []
    best_loss = float("inf")
    for normal in (1, 2, 4, 8):
        checks = hyperplane(parent, normal)
        weights = cut_weights(checks)
        loss = CutLoss(weights, rank=13)
        for restart in (0, 1):
            rng_seed = 130000 + 10 * normal + restart
            rng = np.random.default_rng(rng_seed)
            start = rng.standard_normal(2 * 64 * 13)
            start /= np.linalg.norm(start)
            initial, grad = loss(start)
            direction = rng.standard_normal(start.shape)
            direction /= np.linalg.norm(direction)
            h = 1e-5
            finite_difference = (loss(start + h*direction)[0] - loss(start - h*direction)[0]) / (2*h)
            assert abs(finite_difference - np.dot(direction, grad)) < 1e-8
            assert abs(loss.direct_loss(start) - initial) < 1e-12
            answer = minimize(loss, start, jac=True, method="L-BFGS-B",
                              options=dict(maxiter=400, ftol=1e-15, gtol=1e-10, maxcor=12))
            verified = loss.direct_loss(answer.x)
            assert abs(answer.fun - verified) < 1e-12
            if best_path and verified < best_loss:
                best_loss = verified
                unit = answer.x.view(np.complex128).reshape(64, 13)
                np.savez(best_path, factor=unit / np.linalg.norm(unit), normal=normal,
                         seed=rng_seed, mean_loss=verified)
            results.append(dict(normal=normal, seed=rng_seed, rank=13, initial=initial,
                                iterations=int(answer.nit), final=verified, status=str(answer.message)))
    print(json.dumps(dict(observable="mean of 64*Tr(rho_A^2)-1 over 1716 six-site subsets",
                          trials=results), indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save-best", help="write the best normalized logical factor as an npz")
    main(parser.parse_args().save_best)
