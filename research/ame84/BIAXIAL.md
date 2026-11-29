# Two directions for repairing the exceptional cut

Biaxial nematic order suggests tracking independent directions of change. Here the two observables are the defect of the exceptional marginal and the sum of defects for the other 34. The liquid-crystal order tensor describes orientational order. Equivalence to a ququart marginal constraint would require a separate argument. For instance, four independent pairs of maximally entangled ququarts have maximally mixed one-site states, yet a four-site subsystem consisting of two complete pairs is pure. [Uniaxial versus biaxial character of nematic equilibria in three dimensions](https://pmc.ncbi.nlm.nih.gov/articles/PMC7010394/)

## Local rigidity of the 34 ideal cuts

Let $s$ be the published normalized graph state. Write $e_A=256\operatorname{Tr}(\rho_A^2)-1$, let $B$ denote the cut 1247 ∣ 3568 and let $F$ be the sum of the 34 other $e_A$. At $s$, $F=0$ and $e_B=3$. On normalized states one has $e_A=256\lVert\rho_A-I/256\rVert_F^2$. Thus the kernel of the Hessian of $F$ at $s$ is exactly the simultaneous kernel of the 34 **matrix-valued** marginal derivatives. Differentiating just the scalar purities would give zero on every direction there.

For each nonzero binary mask $t$, the real graph-basis directions are $Z^t s$ and $iZ^t s$. The graph stabilizer and complex conjugation diagonalize the Hessian of each individual cut in these directions. Along the unit-speed arc whose tangent is such a direction, its cut penalty equals the base penalty times $1-u$ plus the graph-basis axis cost times $u$, where $u=\sin^2(2\theta)$. The axis cost is evaluated at $\theta=\pi/4$. This follows from the independent pair of logical half-turn symmetries of each graph-basis pair. [Derivation and integer axis costs](oa1024/phase_recombination/REPORT.md)

Summing the axis costs over just the 34 ideal cuts gives zero in exactly **120** directions. These coincide with the local-unitary tangent space already identified by the one-site Pauli generators. The other **130,950** directions have positive curvature. The smallest positive sum of axis costs is 4, so the smallest positive second derivative of the unaveraged $F$ is 32 in this convention. On a slice transverse to the local-unitary orbit, $F$ has a strict minimum. Consequently, in a neighborhood of $s$, the common exact solution set for these 34 marginals is just the local-unitary orbit. Along that orbit the exceptional cut also keeps its spectrum. This is a local statement at this candidate. [Exact counts](biaxial-result.json) · [Verifier](biaxial_projection_search.py)

## What the proposed soft penalty does

Consider $E=50\sum_{A\ne B} e_A^2+e_B^2$. The ideal cuts incur a penalty of order four in displacement. Along each of the 131,070 real or imaginary graph-basis arcs, let $g_A$ denote its 34 good-cut axis costs and let $b$ denote its exceptional axis cost. Then

$$E(u)=9+6(b-3)u+\left[50\sum_{A\ne B}g_A^2+(b-3)^2\right]u^2.$$

Minimizing this polynomial exactly on $[0,1]$ on every such arc gives $E=150/17<9$. One minimizer has $u=1/34$, mask 1466 and imaginary tangent. It improves the exceptional purity from $68/4352$ to $67/4352$. The physical mean loss **increases from 51/595 to 52/595**. A direct complex Gram calculation checks the example. Exact initialization at $s$ has zero first derivative for the soft objective as well. Finite perturbations can reveal descent of this surrogate even when the physical loss increases.

## Two noncommuting crossing gates, all angles

Represent each ququart by two qubits. On two sites on opposite sides of $B$, choose a nonidentity two-qubit Pauli on each site. Their product $P$ is Hermitian. Apply $e^{i\theta P}$, followed by $e^{i\phi Q}$, choosing $Q$ on another crossing pair sharing exactly one site and anticommuting with $P$. Both angles are arbitrary real numbers.

There are $16\cdot15^2=3,600$ choices for the first crossing Pauli. Given that choice there are 6 choices for the other crossing edge, 8 anticommuting choices at the common site, and 15 nonidentity choices at the new site, or 720 choices altogether. **All 2,592,000 ordered generator pairs** are included.

For this graph, enumeration checks that $P$ and $Q$ have independent stabilizer characters for every pair in this family. The character label of a Pauli with binary masks $(x,z)$ is $z+\Gamma x$ over $\mathbb F_2$. Independence supplies graph stabilizers that change the sign of either generator while preserving the other. They fix the initial graph state up to phase and act by products of local unitaries. Hence each cut purity is an even function of each angle separately. The last angle has period $\pi/2$ because the extra factor $iQ$ is local across any cut. Shifting the first angle by $\pi/2$ moves $P$ through the second gate and reverses its angle; separate evenness gives the same period. Each purity is quartic in the amplitudes, with Fourier frequencies at most four in either angle. Only the constant and $\cos(4\theta)$ terms in the first angle and the constant and $\cos(4\phi)$ terms in the second can survive. Thus the loss is bilinear in $u=\sin^2(2\theta)$ and $v=\sin^2(2\phi)$. Its minimum on the unit square occurs at a corner.

At a corner each gate is the identity or a Clifford Pauli rotation by $\pi/4$. In binary stabilizer coordinates the latter maps a generator $h$ to $h+P$ precisely when the two anticommute. If the 16 generators restricted to one side have binary rank $r$, the opposite side contains $16-r$ independent stabilizers and contributes $2^{16-r}-1$ to the unaveraged cut loss. The enumerator stops testing a corner once its accumulated nonnegative cost already exceeds the incumbent. **The minimum over the entire stated two-gate family, including zero angles, is exactly 3/35.** General two-site Hamiltonians and longer gate sequences are outside this family. [Enumerator](biaxial_pairs.cpp) · [Counts](biaxial-pairs.json)

As an independent check, for one anticommuting pair on sites (1,5) and (2,5) we contracted the full state on all cuts at 50 rational-tangent settings (five angles per gate, two orders). The wrapper compares all 50 losses with the stabilizer-corner interpolation. One setting lowers the exceptional cut penalty to 1, compared with the original 3, but gives mean loss 11/35. [Full-state check](biaxial_gates.py) · [All 50 results](biaxial-gates.json)

## Reproduction

Run from the repository root. The first command reads the integer axis costs. The third builds the C++20 enumerator in a temporary directory and cross-checks the results of the second.

```sh
OPENBLAS_NUM_THREADS=1 python3 research/ame84/biaxial_projection_search.py
OPENBLAS_NUM_THREADS=1 python3 research/ame84/biaxial_gates.py
python3 research/ame84/biaxial_pairs.py
```

These are algebraic arguments with finite integer checks. A topological obstruction to AME(8,4) does not follow from them.

## Lean scope

[BiaxialCorners.lean](BiaxialCorners.lean) checks the interpolation implication for arbitrary real corner scores. If all four are at least a given floor and both mixing parameters belong to [0,1], their bilinear interpolant is at least that floor. The stabilizer-character reduction and the computed endpoint ranks above supply separate premises. The general AME existence proposition is outside the Lean theorem.

Checked with Lean 4.33.1 and Mathlib revision `0df444a360eaa60ab8c11dca51a86af692955474`. From a Mathlib checkout at that revision, run `lake env lean /absolute/path/to/BiaxialCorners.lean`. The successful kernel run reports:

```text
'ame84_bilinear_corner_bound' depends on axioms: [propext, Classical.choice, Quot.sound]
```
