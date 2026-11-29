# AME(8,4): product-space Douglas–Rachford and exact bounds

This round is a bounded investigation. It is NOT a solution of AME(8,4). All state searches use 8 four-dimensional parties; no symmetry restriction is imposed on the pure state.

## Reflection algorithm
For each of the 35 complementary balanced cuts, C_k is the set of amplitude tensors whose 256x256 flattening is unitary divided by 16. Its nearest Frobenius projection is obtained from SVD M=U S V*, P_k(M)=U V*/16. The implementation checks projection normalization, idempotence, and reduced-density identity on a random full-rank input.

In the product space of 35 tensors, A=product C_k and B is the consensus subspace. The iteration is
z <- z + beta*(P_B(2 P_A(z)-z)-P_A(z)).
The lifted iterates are NOT renormalized. The normalized mean of P_A(z) is evaluated as a physical candidate every five iterations and at iteration one. The search is not a proof and need not converge for nonconvex sets.

Three starts: previous best plus noise (beta=1), complex-Gaussian normalized Haar state (beta=1), and an independent Haar state (beta=0.5). Each uses 80 iterations, 35 SVD projections each. Total search projections: 8400; projection checks are separate. Seed 20261130. CPU BLAS threads=1. The precise finished status, history and best loss are recorded in result.json after completion; progress.json is not evidence of completion.

The previous exact graph candidate has loss 8/35, with 27 perfect cuts and eight imperfect cuts. A different older GF4 candidate has 34 perfect cuts and loss 15/35. These must not be conflated.

## Exact bounds and conditional Lean helper
The additional exact two-copy calculation is in ../bounds/two_copy.py. The 9-coefficient candidate from Yu et al. (2021), Theorem 3/Eqs 35-39, has nonnegative spectrum and partial-transpose spectrum for AME(8,4), and realignment trace norm exactly 1. Trace and all swap moments are independently checked. Hence these necessary tests do not refute existence. This is not a higher symmetric-extension SDP.

Source: https://pmc.ncbi.nlm.nih.gov/articles/PMC7881147/

../bounds/SYMMETRY.md explains why restricting the pure state to the 165-dimensional fully permutation-symmetric space is invalid for this goal: every four-party marginal there has rank at most 35, versus the required 256. This excludes only that ansatz.

../bounds/SOSCertificate.lean compiled successfully with standard axioms [propext, Classical.choice, Quot.sound]. It proves a conditional implication from a positive SOS certificate modulo a constraint to infeasibility. Neither an AME certificate nor a formal bridge to ExistsAME is supplied. It is not a solved reduction or target proof and has not been submitted.

## Verification and provenance
verify.py rechecks the saved numerical candidate using singular values of all 35 flattenings, independently of the rho-squared score in search.py. See verification.json after execution. Small floating residuals cannot certify an exact AME state.

AI-assisted code, analysis and report. No claim of novelty or peer review. No target proof submitted to LeftToSolve.

## Completed run

All three 80-iteration runs finished (8400 search projections). Best normalized loss: 0.2285714285714331. Independent SVD loss: 0.22857142857149948. Saved norm: 0.9999999999999999. No improvement over the previous graph candidate within numerical error. No AME candidate found; no nonexistence certificate. All jobs in this round ended.
