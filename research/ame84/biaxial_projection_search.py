"""Separate the exceptional and the 34 ideal marginals at the 3/35 graph state."""
import json
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import numpy as np


def audit():
    root = Path(__file__).resolve().parent / "oa1024/phase_recombination"
    cuts = [(0,) + rest for rest in combinations(range(1, 8), 3)]
    defect = cuts.index((0, 1, 3, 6))
    costs = np.load(root / "axis-costs.npy", allow_pickle=False)[:, :, 1:].astype(np.int64)
    assert costs.shape == (35, 2, 65535)
    good = np.delete(costs, defect, axis=0)
    bad = costs[defect]
    good_sum = good.sum(axis=0)
    all_cost = good_sum + bad
    null = good_sum == 0
    assert np.array_equal(null, all_cost == 3)
    assert int(null.sum()) == 120 and np.all(bad[null] == 3)

    # Along cos(t) s + (i**j) sin(t) s_mask, each cut penalty
    # linearly interpolates between the base and axis values in u = sin(2t)^2.
    # Thus E50(u) = 9 + 6*(b-3)*u + [50*sum(g_i^2)+(b-3)^2]*u^2.
    slope = bad - 3
    quad = 50 * (good**2).sum(axis=0) + slope**2
    classes = np.unique(np.stack((slope.ravel(), quad.ravel()), axis=1), axis=0)
    energy, parameter, best_class = Fraction(9), Fraction(0), None
    for delta, a in classes:
        delta, a = int(delta), int(a)
        if a == 0:
            continue
        u = max(Fraction(0), min(Fraction(1), Fraction(-3 * delta, a)))
        trial = 9 + 6*delta*u + a*u*u
        if trial < energy:
            energy, parameter, best_class = trial, u, (delta, a)
    j, index = np.argwhere((slope == best_class[0]) & (quad == best_class[1]))[0]
    mask = int(index) + 1
    true_loss = (3 + parameter * (int(all_cost[j, index]) - 3)) / 35

    # Cross-check the selected branch directly, allowing complex amplitudes.
    t = np.arcsin(np.sqrt(float(parameter))) / 2
    graph = np.load(root / "graph-signs.npy", allow_pickle=False) / 256
    character = np.array([(-1) ** ((v & mask).bit_count()) for v in range(graph.size)])
    state = ((np.cos(t) + 1j**int(j) * np.sin(t) * character) * graph).reshape((4,)*8)
    direct = []
    for cut in cuts:
        perm = cut + tuple(i for i in range(8) if i not in cut)
        mat = state.transpose(perm).reshape(256, 256)
        residual = mat @ mat.conj().T - np.eye(256)/256
        direct.append(256 * float(np.vdot(residual, residual).real))
    observed = np.asarray(direct)
    assert abs(np.mean(observed) - float(true_loss)) < 1e-12
    assert abs(50*np.square(np.delete(observed, defect)).sum() + observed[defect]**2 - float(energy)) < 1e-11
    return dict(real_tangent_dimension=null.size, good_constraint_kernel=int(null.sum()),
                positive_transverse=int(np.count_nonzero(good_sum)),
                minimum_positive_good_cost=int(good_sum[~null].min()),
                exact_bad_descent_axes=int((slope < 0).sum()),
                weight=50, initial_energy=9, minimum_single_axis_energy=str(energy),
                sine_squared_parameter=str(parameter), example_mask=mask, imaginary_axis=bool(j),
                bad_purity=str((1 + 3 + parameter*int(slope[j,index]))/256),
                actual_loss_of_example=str(true_loss), original_loss="3/35")


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2))
