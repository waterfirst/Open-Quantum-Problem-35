"""Finite-depth two-ququart circuit search. Run with --help for adjustable budgets."""
import argparse
from itertools import combinations
import json
import math
from pathlib import Path
import time

import numpy as np
import torch


ROOT = Path(__file__).resolve().parent
BASELINE = ROOT / "oa1024/phase_recombination/graph-signs.npy"
CUTS = [(0,) + rest for rest in combinations(range(1, 8), 3)]
PERMS = [a + tuple(i for i in range(8) if i not in a) for a in CUTS]
LAYERS = [
    [(0, 2), (1, 4), (3, 5), (6, 7)],
    [(0, 1), (2, 3), (4, 5), (6, 7)],
    [(0, 4), (1, 5), (3, 7), (6, 2)],
    [(0, 3), (1, 6), (2, 4), (5, 7)],
    [(0, 5), (1, 7), (2, 6), (3, 4)],
]


def gate_schedule(layers):
    schedule = []
    for layer in range(layers):
        for pair in LAYERS[layer % len(LAYERS)]:
            perm = pair + tuple(i for i in range(8) if i not in pair)
            schedule.append((perm, tuple(perm.index(i) for i in range(8))))
    return schedule


def apply_gates(state, schedule, params):
    gates = torch.linalg.matrix_exp(0.5j * (params + params.mH))
    shape = state.shape
    for (perm, inverse), gate in zip(schedule, gates):
        matrix = state.permute(perm).reshape(gate.shape[0], -1)
        state = (gate @ matrix).reshape(shape).permute(inverse)
    return state


def loss(state, target, perms=PERMS):
    # Residual form avoids subtracting nearly equal final scalar purities near zero.
    state = state / torch.linalg.vector_norm(state)
    total = torch.zeros((), dtype=torch.float64, device=state.device)
    dim = target.shape[0]
    for perm in perms:
        matrix = state.permute(perm).reshape(dim, dim)
        residual = matrix @ matrix.mH - target
        total = total + torch.view_as_real(residual).square().sum()
    return total * (dim / len(perms))


def independent_spectrum(vector):
    norm = float(np.linalg.norm(vector))
    if not math.isfinite(norm) or abs(norm - 1) > 1e-8:
        raise ArithmeticError(f"unexpected state norm {norm}")
    state = vector / norm
    deviations = []
    for perm in PERMS:
        matrix = state.transpose(perm).reshape(256, 256)
        spectrum = np.linalg.svd(matrix, compute_uv=False) ** 2
        deviations.append(spectrum - 1 / 256)
    errors = np.asarray(deviations)
    return float(256 * np.square(errors).sum(axis=1).mean()), float(np.abs(errors).max())


def save_json(path, data):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    tmp.replace(path)


def search_ame84_unitary_circuit(init_npy_path=BASELINE, num_restarts=12, num_layers=5,
                                 adam_steps=800, lbfgs_steps=250, kick_scale=0.35,
                                 output_dir=None, seed=35084, device=None):
    out = Path(output_dir or (ROOT / "unitary_circuit_run"))
    out.mkdir(parents=True, exist_ok=True)
    if (out / "run.json").exists():
        raise FileExistsError(f"choose a fresh output directory: {out}")
    device = torch.device(device or ("cuda" if torch.cuda.is_available() else "cpu"))
    torch.manual_seed(seed)
    graph = np.load(init_npy_path, allow_pickle=False)
    if graph.shape != (65536,) or not np.all(np.abs(graph) == 1):
        raise ValueError("expected the full 65536-sign baseline")
    start = torch.tensor(graph.reshape((4,) * 8), dtype=torch.complex128, device=device) / 256
    product = torch.zeros_like(start)
    product[(0,) * 8] = 1
    target = torch.eye(256, dtype=torch.complex128, device=device) / 256
    baseline = float(loss(start, target).item())
    if abs(baseline - 3 / 35) > 1e-12:
        raise ArithmeticError("warm-start loss mismatch")
    schedule = gate_schedule(num_layers)
    best_verified = 3 / 35
    run = dict(seed=seed, device=str(device), torch=torch.__version__, restarts=num_restarts,
               layers=num_layers, gates=len(schedule), adam_steps=adam_steps, lbfgs_steps=lbfgs_steps,
               kick_scale=kick_scale, warm_start_loss=baseline, best_verified_loss=best_verified,
               status="running", trials=[])
    save_json(out / "run.json", run)
    progress_file = out / "progress.json"

    def assess(state, value, trial, phase, step):
        nonlocal best_verified
        if not math.isfinite(value):
            raise FloatingPointError("nonfinite loss")
        tolerance = min(1e-10, 1e-6 * best_verified)
        if value >= best_verified - tolerance:
            return
        vector = state.detach().cpu().numpy().copy()
        score, max_error = independent_spectrum(vector)
        if abs(score - value) > 1e-9:
            raise ArithmeticError("Gram and SVD losses disagree")
        if score < best_verified - tolerance:
            best_verified = score
            temporary = out / "state.tmp.npy"
            np.save(temporary, vector)
            temporary.replace(out / "ame84_best_circuit_state.npy")
            run.update(best_verified_loss=score, best_trial=trial, best_phase=phase,
                       best_step=step, max_eigenvalue_error=max_error)
            save_json(out / "run.json", run)
            print(f"Improved SVD-verified numerical candidate: {score:.15g}", flush=True)

    for trial in range(1, num_restarts + 1):
        t0 = time.monotonic()
        warm = trial <= max(1, num_restarts * 2 // 3)
        initial = start if warm else product
        scale = kick_scale * (1 + 0.5 * (trial % 3)) if warm else 1.2
        params = (scale * torch.randn((len(schedule), 16, 16), dtype=torch.complex128,
                                      device=device)).requires_grad_()
        adam = torch.optim.Adam([params], lr=0.04)
        scheduler = torch.optim.lr_scheduler.CosineAnnealingLR(adam, max(1, adam_steps), eta_min=1e-5)
        lowest = math.inf

        def evaluate(optimizer, phase, step):
            nonlocal lowest
            optimizer.zero_grad(set_to_none=True)
            state = apply_gates(initial, schedule, params)
            objective = loss(state, target)
            value = objective.item()
            assess(state, value, trial, phase, step)
            lowest = min(lowest, value)
            if step == 1 or step % 50 == 0:
                data = dict(trial=trial, phase=phase, step=step, loss=value, trial_best=lowest,
                            best_verified_loss=best_verified, seconds=time.monotonic() - t0)
                save_json(progress_file, data)
                print(json.dumps(data), flush=True)
            objective.backward()
            return objective

        for step in range(1, adam_steps + 1):
            evaluate(adam, "Adam", step)
            adam.step()
            scheduler.step()
            if best_verified < 1e-12:
                break
        calls = 0
        if lbfgs_steps and best_verified >= 1e-12:
            optimizer = torch.optim.LBFGS([params], lr=1, max_iter=lbfgs_steps, history_size=50,
                                          line_search_fn="strong_wolfe")
            def closure():
                nonlocal calls
                calls += 1
                return evaluate(optimizer, "LBFGS", calls)
            optimizer.step(closure)
        with torch.no_grad():
            final = apply_gates(initial, schedule, params)
            final_loss = loss(final, target).item()
            assess(final, final_loss, trial, "final", calls)
        result = dict(trial=trial, start="graph" if warm else "product", scale=scale,
                      final_loss=final_loss, lowest_evaluated_loss=min(lowest, final_loss),
                      lbfgs_evaluations=calls, seconds=time.monotonic() - t0)
        run["trials"].append(result)
        save_json(out / "run.json", run)
        print(json.dumps(result), flush=True)
        if best_verified < 1e-12:
            break
    run["status"] = "numerical_candidate" if best_verified < 1e-12 else "completed"
    save_json(out / "run.json", run)
    print("Best verified loss including baseline:", best_verified, flush=True)
    return run


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--init-npy-path", type=Path, default=BASELINE)
    parser.add_argument("--num-restarts", type=int, default=12)
    parser.add_argument("--num-layers", type=int, default=5)
    parser.add_argument("--adam-steps", type=int, default=800)
    parser.add_argument("--lbfgs-steps", type=int, default=250)
    parser.add_argument("--kick-scale", type=float, default=0.35)
    parser.add_argument("--seed", type=int, default=35084)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--device", choices=["cuda", "cpu"])
    args = parser.parse_args()
    if min(args.num_restarts, args.num_layers) < 1 or min(args.adam_steps, args.lbfgs_steps, args.kick_scale) < 0:
        parser.error("invalid iteration count, layer count or scale")
    search_ame84_unitary_circuit(**vars(args))
