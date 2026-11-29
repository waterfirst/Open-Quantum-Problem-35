# AME(8,4): first computational investigation

Status: NOT SOLVED. First bounded experiment completed. No background search is running. No Lean proof or public proof submission was made. Files reside on the external drive.

## Target and literature scope
Target: `OpenQuantumProblem35.ame_8_4_open : ExistsAME 8 4` in pinned formal-conjectures commit 9097e2f90e66d2f6244209cb1c07f7120d17ec53. Its IsAME requires normalization and maximally mixed half-system reductions under every permutation. The public API returned solution=null when checked on 2026-11-29. This is a search-bounded status check, not a proof that no solution exists elsewhere.

Sources consulted:
- https://oqp.iqoqi.oeaw.ac.at/existence-of-absolutely-maximally-entangled-pure-states (definition and background)
- https://arxiv.org/abs/2608.01011v1 (abstract: seven-party classification; not a solution to the eight-party target)
- https://arxiv.org/html/2603.18193v3 (canonical Z_d graph-state obstruction; do not extend it indiscriminately to GF(4) constructions)
- https://lefttosolve.com/api/problems/OpenQuantumProblem35.ame_8_4_open (current target status)

The desk redirected the exact AME request to an unrelated Erdos event problem. That lease was immediately released. This is a LOCAL investigation, not an active AME desk lease.

## Exact ansatz
GF(4) is F2[a]/(a^2+a+1), encoded as 0,1,a,a+1. For symmetric zero-diagonal G use amplitudes
psi(x) = (-1)^[Tr(sum_{i<j} G_ij x_i x_j)] / 256,
where x ranges over GF(4)^8. Tr(y)=y+y^2 is the absolute trace to F2.

Across A|B the reduced density entries are character sums over x_B. Nonzero difference delta_A survives iff delta_A^T G_AB=0, using nondegeneracy of the trace pairing. Thus full GF(4) rank of each 4x4 cross block suffices for a maximally mixed four-party reduction. Complementary cuts are redundant: 35 distinct balanced bipartitions.

## Experiment and verification
Run `python3 search.py`, then `OPENBLAS_NUM_THREADS=1 python3 verify_state.py`, then `python3 neighborhood.py`.
Seed: 20261129. The first search made 8265 candidate evaluations, including all 256 symmetric circulant matrices, 3000 random matrices, and local moves with restarts (evaluations need not be distinct).
Controls: exhaustive binary four-party graphs have no all-cuts-full-rank example; a GF(4) four-party positive control is found. Rank calculations were cross-checked by independent kernel enumeration.

Best candidate: 34 of 35 full-rank cuts. The remaining cut has GF(4) rank 2, not 4. Independent code reconstructs all 65536 signed amplitudes using polynomial field arithmetic and performs exact integer partial traces on all 35 cuts. Normalization is 1; 34 reductions equal I/256. The cut {1,5,6,7}|{2,3,4,8} has purity 1/16 instead of 1/256. It is NOT an AME state. “34/35” is not a percentage of the theorem solved.

Machine-readable outputs: result.json, state-verification.json, neighborhood.json. The neighborhood experiment exhausts one- and two-edge changes around this one candidate only.

## Limitations and next scientific step
This restricted finite search cannot prove existence or nonexistence of arbitrary AME(8,4), and the computation is not Lean-certified. No novelty claim is made for the near-candidate. A useful next step is to derive the obstruction of its failing cut and test a precisely specified wider ansatz (for example nonquadratic phases); preserve all 35 density conditions, rather than just optimizing an average. The full unrestricted state has 65536 complex amplitudes, so a blind dense search is not the first choice.

AI disclosure: literature triage, code, and this record were prepared by Codex; no independent human peer review has been performed.
