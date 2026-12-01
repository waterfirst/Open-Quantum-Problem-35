# Thirteen qubits and six-site marginals

Pandya subsequently gave a closed-form mixed-phase AME(13,26) construction using collective cancellation. The six-uniform qubit seed of rank 9 through 13 remains a separate question. [Author’s public construction and exact checker](https://github.com/palashpandya/ame-constructions-composite)


A rank of 9 through 13 for a six-uniform mixture on 13 qubits would suffice for AME(13,26). At this field size the 14-party parent is available. At field sizes 9 and 11 the parent is a separate requirement. The published unrestricted rank interval is 9 through 16. [Pandya, Theorem II.6, Proposition II.7, Appendix F.4](https://arxiv.org/html/2611.17216v2)

## A restriction on the support of any solution

A six-uniform state has zero expectation on every nonidentity Pauli of weight at most six. Consider a stabilizer space of dimension 32 containing its support. All nonidentity stabilizers must have weight at least seven, since their expectations have magnitude one. Physical Paulis anticommuting with a check compress to zero in this space. The remaining Paulis act as logical Paulis, with representatives differing by stabilizers and signs. Call a nonidentity logical label free when *none* of its physical representatives has weight at most six. Only free labels can occur with nonzero coefficients in the logical density matrix.

If two independent commuting logical Paulis P and Q, and their product, were all free, the normalized joint projector (I+P)(I+Q)/32 would give a rank-eight six-uniform state. Proposition II.7 excludes that rank. Thus no such triple can be free. Write H = 32ρ − I on the logical space. The trace of H³ is zero. A product of three traceless Pauli terms contributes only when its binary labels sum to zero. For commuting terms this would require the excluded triple. For anticommuting terms the two orders obtained by swapping adjacent terms cancel. Repeated labels also have zero trace in a triple.

Put t = Tr(ρ²). Expanding the cubic identity yields 32² Tr(ρ³) − 3·32t + 2 = 0. The eigenvalues of a density matrix obey Tr(ρ³) ≥ t² by Cauchy–Schwarz. Consequently (32t − 1)(32t − 2) ≤ 0, so t ≤ 1/16. The rank is at least 1/t ≥ 16. A smaller stabilizer space is contained in one of dimension 32 by dropping checks. A rank-9 through rank-13 solution would therefore require a stabilizer space of dimension at least 64 to contain its support. This statement allows arbitrary complex densities and unequal eigenvalues inside the space. It leaves the unrestricted rank question open.

## Exact finite checks and a rank-13 search

For the published rank-16 seed, all 255 nonidentity logical Pauli labels have representatives of weight at most six. The only six-uniform state on this support is its normalized projector. Each of the 511 index-two stabilizer subgroups gives a 32-dimensional enlargement containing the seed. In all 511 the enumeration finds zero commuting free triples. For 510 there is also a binary character that flips every free term. Thus the minimum rank in each of these particular spaces is exactly 16. [Coset enumeration](rank13_search.py) · [Integer results](rank13-exact.json)

Four 64-dimensional stabilizer spaces were obtained by dropping a second check from the enlargement without a common sign flip. A normalized complex 64-by-13 factor parameterized each density matrix. Two seeded L-BFGS searches per space used the mean of 64 Tr(ρ_A²) − 1 over the 1,716 six-site subsets. Each squared weight-w Pauli moment appears with multiplicity binom(13−w,6−w). The smallest measured value across the eight runs was 0.001459944648. The saved factor has rank 13. An independent calculation encoded it into the 8,192-dimensional physical space and computed all 1,716 reduced density matrices. It gave the same mean and a maximum single-subset deviation score of 0.09871101937. The result is a numerical upper bound for this loss at rank 13. The global minimum could still be zero. [Search log](rank13-factor.json) · [Physical audit](rank13-marginals.json)

Run from this directory using Python, NumPy 2 and SciPy.

```bash
python3 rank13_search.py
OPENBLAS_NUM_THREADS=1 python3 rank13_factor.py --save-best /tmp/ame13-best.npz
OPENBLAS_NUM_THREADS=1 python3 rank13_marginals.py rank13-best.npz
```
