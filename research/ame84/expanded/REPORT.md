# AME(8,4): polarization, Mueller calculus, electron-spin interactions, and unrestricted search

Status: NOT SOLVED. This is a bounded computational investigation, not an exhaustive search or a nonexistence proof. No AME proof was submitted. AI-assisted calculations and writing by Codex; no human peer review.

## Target and representation
Eight 4-level parties, each represented by two distinguishable two-level systems. The two levels may be photon H/V polarization or electron up/down spin. Replacing one encoding by the other does not itself change the abstract Hilbert space or entanglement. The 35 relevant cuts keep each pair together. These are ideal state simulations, not experiments on real photons/electrons.

Mueller matrices describe Stokes-vector transformations; their 4x4 size is NOT the Hilbert dimension of a four-level particle. For lossless local optics, the corresponding Jones unitary was applied to the full 16-qubit wavefunction. The full joint quantum state, not just single-photon Stokes vectors, determines entanglement.

## Completed approaches and results
1. Earlier GF(4) weighted graph search: 8265 candidate evaluations, best 34/35 exact cuts; failed cut rank 2 over GF(4). No solution.
2. Earlier paired-qubit graph search: 500001 reported evaluations (plus restart evaluations); 27/35 exact cuts and lower average purity than the first candidate. No solution.
3. Linear/circular/diagonal/quarter-wave local Mueller-Jones transformations: four patterns, all 35 cuts each. Largest purity change 2.26e-17. Same entanglement; no improvement.
4. Electron-spin exchange: U(theta)=cos(theta)I-i sin(theta)SWAP on six interparty spin pairs, theta=pi/8 or pi/4 (12 trials). Best loss 0.30367656 versus baseline 0.22857143; worse. This is the exchange unitary up to global phase, not a fully optimized physical spin-control sequence.
5. Nonquadratic three-spin controlled phases: four triples and two phases (8 trials). Best loss 0.33571429; worse. These are mathematical three-body gates, not a claim of available hardware.
6. All 65536 complex amplitudes free, normalized, using analytic-gradient L-BFGS-B: perturbed graph start converged in 31 iterations/34 evaluations back to baseline within floating-point error; random start stopped at the prescribed 50 iterations/51 evaluations with loss 0.54417213. This searches a full-state parameterization locally, not all states globally.
7. Alternating polar-decomposition projections: two starts, ten sweeps of 35 cuts each, damping 0.2 (700 projections). See projection-result.json for the finished history and best score.

Loss = 256 * mean_A Tr(rho_A^2) - 1. An exact AME state has loss zero. The original exact graph candidate has loss 8/35=0.228571428571..., mean purity 43/8960=0.004799107142857..., compared with the required 1/256=0.00390625. The tiny numerical loss difference around 1e-14 is rounding, not an improvement.

## Verification
- Graph candidates were previously checked using exact integer partial traces.
- Mueller matrices were checked against Jones action on Stokes vectors, and all 35 full-state reductions were recomputed.
- Analytic full-state gradient was checked by a central directional finite difference (difference about 1.82e-9).
- Independent SVD-based validation of the best numerical state reproduces loss to about 1e-13. Tiny perturbations cause some near-maximal cuts to fail a 1e-8 numerical threshold; do not substitute this approximate state for the original exact graph certificate.
- `LocalPurity.lean` compiles: `local_conjugation_preserves_trace_square` proves trace-square invariance when V*U=I. Axioms: propext, Classical.choice, Quot.sound. This is a known algebraic fact, not a novel theorem or a proof of AME(8,4). Applying it to local quantum operations also uses the standard reduced-state conjugation identity, which was explained analytically, not formalized in this file.

## Sources and scope
- NIST Mueller/Jones definitions: https://pages.nist.gov/SCATMECH/docs/muellermatrix.htm and https://pages.nist.gov/SCATMECH/docs/elements.htm
- Electron-spin exchange gates: https://www.nature.com/articles/s41467-024-52795-4 and https://www.nature.com/articles/s41586-019-1381-2
- Target definition and provenance are in ../README.md. No claim that the whole literature has been exhausted.

## Scientific conclusion
No successful AME candidate was found. Local basis changes cannot repair the known bad reductions; tested interparty exchange and three-body gates also did not help. Broader local numerical methods did not establish existence or nonexistence. Further research could change structured ansatze, pursue quantum-MDS constructions, or seek rigorous bounds; none of those unperformed approaches is presented as completed here.

Artifacts: run.py, result.json, best-state.npy, verify_svd.py, independent-verification.json, projection.py, projection-result.json, LocalPurity.lean, lean-check.log. Mueller artifacts are in ../polarization/mueller_check.py and mueller-result.json. All large files remain on the external drive.
