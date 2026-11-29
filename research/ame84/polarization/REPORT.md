# Polarization-encoded AME(8,4): bounded experiment

Status: NOT SOLVED. Computation completed; no background search and no proof PR. No novelty claim. AI-assisted investigation by Codex, not independently peer reviewed.

## Physical encoding and exact target
One party is two distinguishable photons with polarization basis HH, HV, VH, VV. Eight parties therefore use sixteen polarization qubits. Equivalently, one can encode two qubits in polarization and path of each of eight photons, but no optical hardware was simulated or operated here. This is AME(8,4), not AME(16,2): cuts keep each two-qubit party intact.

Experimental encoding references (primary sources):
https://www.nature.com/articles/srep33475
https://qopt.postech.ac.kr/wp-content/uploads/2020/12/070329pra.pdf
These establish encoding context only, not an AME(8,4) construction.

A local polarization rotation cannot repair the previous candidate: for U= tensor_i U_i, every party cut transforms rho_A to U_A rho_A U_A^dagger. Its eigenvalues, rank, and purity are unchanged. This holds even for arbitrary local U(4) within a party, not just independent waveplate rotations.

## Enlarged ansatz
Start from |+>^16 and apply CZ on selected graph edges. Each amplitude is exactly +/-1/256. Internal edges within a two-qubit party are omitted because they are local unitaries for all relevant party cuts. There are 112 interparty binary edges. The previous GF(4) construction supplies constrained 2x2 binary blocks (3 choices of nonzero GF(4) weight plus zero); allowing every 2x2 binary block enlarges the search family.

For a balanced party cut, the cross adjacency is 8x8 over GF(2). Its rank r determines reduced-state purity 2^-r. All 35 complementary-distinct cuts must have r=8. Optimize sum_A 2^(8-r_A); minimum 35 is an exact AME graph-state candidate. All arithmetic in the rank checks is binary integer arithmetic.

## Reproduction
Compile `g++ -O3 -std=c++17 search.cpp -o search`, run `./search > result.json 2> search.log`, then `OPENBLAS_NUM_THREADS=1 python3 verify.py`.
Fixed seed 20261130; 100 runs of 5000 edge proposals plus baseline = 500001 reported evaluations. Restart score evaluations are additional and not counted by that counter. Simulated annealing is bounded, not exhaustive. baseline.txt is the exact binary trace-map embedding of the earlier GF(4) candidate; cost 50 is checked before searching.

## Results
Previous candidate: 34 rank-8 cuts, one rank-4 cut; cost 50. Average purity 50/(35*256)=0.005580357142857143; worst purity 1/16.
New candidate: 27 rank-8 cuts, eight rank-7 cuts; cost 43. Average purity 43/(35*256)=0.004799107142857143; worst purity 1/128. Required purity for EVERY cut: 1/256.
Thus average excess purity decreased from 15/(35*256) to 8/(35*256), but the count of exactly successful cuts fell from 34 to 27. Neither is an AME solution. The new candidate is better only under the declared average-purity objective, not in every sense.

Independent verification: verify.py constructs 65536 amplitudes directly and computes all 35 partial traces using integer matrix products. It verifies normalization and matches the C++ rank-derived purity for every cut. No floating-point tolerance determines success. verification.json has each cut's exact numerator and denominator.

## Limits and next step
This covers polarization-qubit graph states with fixed pairing only. It is not a no-go theorem for arbitrary polarization states or all stabilizer constructions. No Lean certificate or complete optical implementation is claimed. A possible next extension is non-Clifford interparty phase interactions or genuinely nonquadratic amplitudes, with the same all-cuts check. Hardware postselection probabilities, indistinguishability, loss, and gate resources would require separate analysis.
