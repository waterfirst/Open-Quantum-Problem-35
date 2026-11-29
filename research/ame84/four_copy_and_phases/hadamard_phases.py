"""Search continuous phases with the formerly deficient cut exactly unitary."""
import itertools
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

def load_support():
    data = Path(__file__).resolve().parents[1]/"oa1024"
    raw = np.load(data/"support.npy", allow_pickle=False)
    labels = raw[:,:5]@np.array([256,64,16,4,1])
    assert np.array_equal(np.sort(labels), np.arange(1024))
    records = json.loads((data/"result.json").read_text())["cuts"]
    cuts = [tuple(x-1 for x in rec["A"]) for rec in records]
    blocks = labels[np.array([rec["phase_blocks"] for rec in records])]
    signs = np.load(data/"phase_recombination/quadratic-signs.npy", allow_pickle=False)
    return raw[np.argsort(labels)], signs, cuts, blocks


def search():
    words, signs, cuts, blocks = load_support()
    bad = cuts.index((0,1,3,6))
    idx = blocks[bad]
    assert np.array_equal(np.sort(idx.ravel()), np.arange(1024))
    identity = np.eye(4)
    rng = np.random.default_rng(20261129)
    base_loss = 3/35
    records = []
    best = np.inf
    start_patterns = []
    for perm in itertools.permutations(range(4)):
        b = signs.copy()
        b[idx[:,np.arange(4),perm]] *= -1
        mat = b[blocks]
        residual = mat @ mat.swapaxes(-1,-2) - 4*identity
        energy = np.sum(residual**2)/(35*4096)
        start_patterns.append((energy, perm))
    start_patterns.sort()

    for trial, width in enumerate([.18,.65,1.4,None,None,None]):
        if trial < 3:
            perm = np.tile(start_patterns[0][1], (64,1))
        else:
            perm = np.stack([rng.permutation(4) for _ in idx])
        b = signs.copy()
        b[idx[np.arange(64)[:,None], np.arange(4)[None,:],perm]] *= -1
        # A variable phase on rows 0,1 and their two matched columns preserves orthogonality.
        mask = np.zeros((64,4,4))
        for block, p in enumerate(perm):
            mask[block, :2, :][:,p[:2]] = 1
        assert np.all(mask.sum(axis=(1,2)) == 4)
        def amplitudes(x):
            angles = x.reshape(64,8)
            cols = np.pad(angles[:,4:7],((0,0),(0,1)))
            phi = angles[:,:4,None] + cols[:,None,:] + angles[:,7,None,None]*mask
            z = np.empty(1024,complex)
            z[idx] = b[idx]*np.exp(1j*phi)
            return z

        def evaluate(x):
            z = amplitudes(x)[blocks]
            residual = z @ z.conj().swapaxes(-1,-2) - 4*identity
            energy = np.vdot(residual,residual).real/(35*4096)
            local = 4*(z.conj()*(residual @ z)).imag/(35*4096)
            grad = np.bincount(blocks.ravel(),weights=local.ravel(),minlength=1024)[idx]
            params_grad = np.column_stack((grad.sum(axis=2),grad.sum(axis=1)[:,:3],
                                           (mask*grad).sum(axis=(1,2))))
            return energy,params_grad.ravel()

        x = (rng.uniform(-np.pi,np.pi,512) if width is None else rng.normal(0,width,512))
        direction = rng.normal(size=512)
        delta = 1e-6
        center, gradient = evaluate(x)
        difference = (evaluate(x+delta*direction)[0]-evaluate(x-delta*direction)[0])/(2*delta)
        assert abs(gradient @ direction-difference) < 1e-8
        opt = minimize(evaluate, x, jac=True,method="L-BFGS-B",
                       options={"maxiter":220,"ftol":2e-13,"gtol":2e-9})
        state = amplitudes(opt.x)
        zbad = state[idx]
        defect = float(np.max(np.abs(zbad @ zbad.conj().swapaxes(-1,-2)-4*identity)))
        assert defect < 2e-12
        records.append(dict(start=trial+1,initial=float(center),loss=float(opt.fun),
                            iterations=int(opt.nit),optimizer_message=opt.message,
                            largest_bad_block_gram_error=defect))
        if opt.fun < best:
            best, best_state = float(opt.fun),state.copy()
    tensor = np.zeros((4,)*8,complex)
    tensor[tuple(words.T)] = best_state/32
    errors = []
    for cut in cuts:
        perm = cut+tuple(i for i in range(8) if i not in cut)
        mat = tensor.transpose(perm).reshape(256,256)
        diff = mat @ mat.conj().T - np.eye(256)/256
        errors.append(256*float(np.vdot(diff,diff).real))
    independent = float(np.mean(errors))
    assert abs(best-independent)<1e-12
    if independent < base_loss-1e-9:
        np.save(Path(__file__).with_name("improved-candidate.npy"), best_state)
    return dict(seed=20261129,parameter_count=512, exact_cut=[1,2,4,7],
                independent_dense_loss=independent, trials=records)


if __name__ == "__main__":
    print(json.dumps(search(), indent=2))
