# Audit of supplied 3-copy/S0 argument and cyclic-projection pilot

No AME existence or nonexistence proof is established here.

## Exact counterexample to the proposed stabilizer no-go
Use four independent ququart Bell pairs, each (|00>+|11>+|22>+|33>)/2. This is a stabilizer state (also in the characteristic-two ququart stabilizer convention). For one pair the unnormalized alternating purity sum is 1-1/4-1/4+1=3/2. For four independent pairs it is (3/2)^4=81/16, not an integer. The normalized all-antisymmetric probability is 81/4096. audit.py independently enumerates all 256 subsets and verifies this exactly. The user's claim that this S0 normalization is integer for every stabilizer state is false. This refutes the proposed argument, not any separately established restricted stabilizer no-go theorem. Whether an AME state exists remains undecided.

## 3-copy code review (not rerun)
- The 1287 weak compositions split into 741 with a bucket at least 4 and 546 others, as confirmed by exact enumeration. The latter count says only that this support shortcut does not fix them; it does not prove independent unknowns.
- For d=4, the U(4) multiplicity of the S3 standard irrep is 20, not 10. The isotypic space has dimension 2*20=40; 20+40+4=64.
- Projecting onto an isotypic component does not turn every group element into its normalized character. Independent local S3 conjugation changes the individual moment constraints. The user correctly notices this later; earlier 'contradictions' are artifacts of that invalid replacement.
- Global copy-symmetric support is a valid necessary restriction. 1714 real symmetric block entries is the corrected count, not 1718.
- For d=2 the partition (1,1,1) has zero multiplicity; sectors with c>0 must be removed. The supplied builder does not do this. Thus its qubit controls test a weaker, nonphysical enlarged block model.
- The PSD clipping projection uses the Frobenius metric. Packing off-diagonal entries unscaled and using ordinary Euclidean affine projection uses a different metric. Use svec with sqrt(2)*X_ij off diagonal, and sqrt(2)*M_ij in rows for symmetric M. For a general real M first symmetrize: (M+M.T)/2.
- Failure of 3000 iterations to converge is not an infeasibility certificate. Numerical convergence is only an approximate feasible point of the encoded relaxation, not state existence or exact feasibility.
- Known expectation equations alone are not proof that all full marginal-operator consistency equations or PPT constraints were encoded.
- A maximum block size of 43 does not guarantee sub-second construction/solution. Operator assembly and conditioning must be measured.

## Search code review and pilot
The supplied update psi <- normalize(psi+alpha*(P_k psi-psi)) is sequential overrelaxed alternating projection, not Douglas-Rachford. It does not guarantee escaping local minima. Earlier local code also used 256x256 flattenings rather than a 65536x65536 density matrix.
The supplied S0 function uses floating arithmetic, despite the name 'exact'; it computes the unnormalized alternating sum, 256 times the all-antisymmetric probability. Its comment purity=||M||_F^4 is false; the actual singular-value fourth-power sum is correct. The supplied search merely prints S0 after a small loss and neither filters candidates with it nor requires an S0 tolerance before announcing success.

A CPU one-thread pilot is implemented in search.py: one Haar start, 40 sweeps, alpha=1.25 until sweep 27 and alpha=1 thereafter, 1400 projections, seed 20261201. This is a bounded pilot, not the requested example's full 10x300 run or the suggested 50x600 run. result.json records completion, timing, loss and independent all-cut SVD validation when finished. A numerical candidate is never labeled a proof. No automatic algebraic reconstruction guarantee is assumed.

AI-assisted audit and computation. No submission to LeftToSolve. The supplied 3-copy execution transcripts have not been independently reproduced in this round.
