"""Recover known small AME controls after a reversible two-site perturbation."""
from itertools import combinations, product
import json

import torch
from search_ame84_unitary_circuit import apply_gates, loss


def small_state(n, d):
    psi = torch.zeros((d,)*n, dtype=torch.complex128)
    if (n,d) == (4,3):
        for a,b in product(range(3), repeat=2):
            psi[a,b,(a+b)%3,(a+2*b)%3] = 1/3
    elif (n,d) == (6,2):
        edges = [(i, (i+1)%5) for i in range(5)] + [(i,5) for i in range(5)]
        for x in product(range(2), repeat=6):
            psi[x] = (-1)**sum(x[a]*x[b] for a,b in edges)/8
    return psi


def control(n,d):
    torch.manual_seed(35)
    ideal = small_state(n,d)
    cuts = [(0,) + tail for tail in combinations(range(1,n), n//2-1)]
    perms = [cut + tuple(i for i in range(n) if i not in cut) for cut in cuts]
    dim = d**(n//2)
    eye = torch.eye(dim, dtype=torch.complex128)/dim
    target_loss = float(loss(ideal,eye,perms))
    identity = tuple(range(n))
    schedule = [(identity,identity)]
    shape = (1,d*d,d*d)
    disturbed = apply_gates(ideal,schedule,0.35*torch.randn(shape,dtype=torch.complex128))
    initial = float(loss(disturbed,eye,perms))
    params = torch.zeros(shape,dtype=torch.complex128,requires_grad=True)
    def objective():
        return loss(apply_gates(disturbed,schedule,params),eye,perms)
    optimizer = torch.optim.Adam([params],lr=0.035)
    for _ in range(120):
        optimizer.zero_grad()
        objective().backward()
        optimizer.step()
    optimizer = torch.optim.LBFGS([params],max_iter=160,history_size=30,
                                  tolerance_grad=1e-14,tolerance_change=1e-20,
                                  line_search_fn="strong_wolfe")
    def closure():
        optimizer.zero_grad()
        score = objective()
        score.backward()
        return score
    optimizer.step(closure)
    final = float(objective().detach())
    assert target_loss < 1e-26 and initial > 1e-4 and final < 1e-13
    return dict(n=n,d=d,ideal_loss=target_loss,kicked_loss=initial,recovered_loss=final)

if __name__ == "__main__":
    torch.set_num_threads(1)
    print(json.dumps([control(4,3),control(6,2)],indent=2))
