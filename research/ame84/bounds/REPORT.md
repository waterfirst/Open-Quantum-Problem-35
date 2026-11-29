# AME(8,4) necessary-condition audit

Status: existence and nonexistence remain undecided. Exact rational arithmetic, not a numerical LP infeasibility claim. AI-assisted analysis/code; not peer reviewed or Lean-certified.

For an AME(n,q) pure state, p_k = q^(-min(k,n-k)). Set U_k = binomial(n,k)*p_k. Solve the triangular identities q^k U_k = sum_{j=0}^k binomial(n-j,k-j) A_j. This fixes every A_j; optimization is unnecessary for these constraints.

For n=8,q=4:
A = [1,0,0,0,0,840,4620,21000,39075].
All entries are nonnegative, sum to 65536, and satisfy the rank-one quantum MacWilliams identity exactly.

The generalized shadow expression for a fixed subset T of size t is
sum_{a=0}^t sum_{b=0}^{8-t} (-1)^a binomial(t,a) binomial(8-t,b) p_(a+b).
For t=0,...,8 its values are:
[1475/128,0,555/128,0,195/128,0,75/128,0,3/128].
Every value is nonnegative. This checks M=N=rho in the generalized inequalities, not arbitrary choices of positive operators. Independent enumeration of all 256 subsets S and all 256 subsets T agrees with the compressed calculation.

Controls: AME(4,2) violates the shadow inequality (-1/2); AME(8,3) violates it (-32/81). AME(4,3) and AME(6,2) pass. Feasibility is only necessary, not sufficient.

## Corrections to the supplied diagnosis
- The GF(4) candidate has 34 full-rank cuts and one rank-2 cut, giving loss 15/35, NOT 8/35. The paired-qubit graph candidate has 27 full-rank cuts and eight rank-7 cuts, giving loss 8/35. The full-amplitude optimizer was initialized near the latter.
- 4^8 = 2^16 = 65536. Pairing two qubits per party does not enlarge the unrestricted Hilbert space when every cut keeps the pairs together.
- Finite unsuccessful searches do not establish a probability of nonexistence, or certify a local minimum by themselves.
- A universal stabilizer impossibility claim requires a precise theorem and stabilizer definition. It was not established by this audit; Z4-graph exclusions must not be silently extended to every GF4/additive stabilizer model.
- The checked local Lean file has a separate ame_8_4_open target as well as the overall oqp_35 classification. Solving the selected case does not require solving the entire classification.
- Douglas-Rachford is a plausible subsequent experiment, not a guaranteed escape or convergence method for these nonconvex constraints. No DR run is included in this audit.

Source: Huber, Eltschka, Siewert and Guhne, Bounds on absolutely maximally entangled states from shadow inequalities, and the quantum MacWilliams identity, https://arxiv.org/html/1708.06298v2 (Eq. 1 and enumerator identities).

Reproduce: python3 check.py
Artifacts: check.py, result.json. No proof or claim submitted to LeftToSolve.
