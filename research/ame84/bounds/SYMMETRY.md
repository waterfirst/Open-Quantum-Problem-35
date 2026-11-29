# Safe and unsafe symmetry reductions for AME(8,4)

## Fully symmetric pure-state ansatz is excluded
If U_pi |psi> = |psi> for every permutation of the eight parties, the state lies in Sym^8(C^4), of dimension binomial(11,8)=165. For a four-party cut, the coefficient matrix has its row space in Sym^4(C^4), of dimension binomial(7,4)=35. Equivalently, the four-party reduced density operator is supported on this 35-dimensional subspace.

For any normalized positive density matrix of rank r, Cauchy-Schwarz gives 1=(sum lambda_i)^2 <= r sum lambda_i^2. Thus every balanced marginal of such a symmetric pure state has purity >=1/35, whereas AME(8,4) needs 1/256 and rank 256. Consequently there is no fully permutation-invariant AME(8,4) pure state. The averaged loss 256*mean(purity)-1 is at least 221/35 in this restricted ansatz.

This is an elementary exclusion of a restricted ansatz, NOT exclusion of AME(8,4). It does not exclude symmetry under smaller groups or combined permutation/local-unitary actions. It is an analytic derivation here, not a Lean-checked theorem.

## Valid two-copy reduction
Yu et al., Nature Communications 12,1012 (2021), Theorem 3, Eqs 35-39:
https://pmc.ncbi.nlm.nih.gov/articles/PMC7881147/

Average |psi><psi| tensor |psi><psi| under matching local unitaries and party permutations. This makes a mixed two-copy operator invariant, and preserves separability across the two copies; it does not assert that psi is a symmetric pure state. The invariant candidate has n+1=9 coefficients of permutation sums of tensor products of local swaps and identities.

The exact script two_copy.py evaluates those coefficients and checks all swap moments, normalization of the operator and its partial transpose, and eigenvalues. For (8,4), the operator and partial transpose are positive. The realignment trace norm is exactly 1, so that necessary separability criterion does not exclude it either. These tests leave separability undecided. Higher symmetric-extension SDPs have NOT been implemented here.

## SOS bridge
SOSCertificate.lean is a conditional implication: a positive epsilon and an exact SOS identity modulo a constraint exclude a simultaneous zero. It neither supplies an AME certificate nor proves that an AME state gives the encoded constraints. A genuine result needs both additional ingredients. No submission is warranted by this conditional helper alone.
