# A nineteen-party family from a qubit mixture and polynomial evaluations

For every odd prime power $q\ge128$, the following formula constructs an $\mathrm{AME}(19,2q)$ pure state. At $q=131$ this gives $\mathrm{AME}(19,262)$. This is a deduction from a published coupling and a published classical code. We have not established historical priority for these parameter pairs. The November 2026 preprint gives specific thresholds through 17 parties and a general sufficient threshold of $2^{17}$ at 19 parties. [Coupling proposition II.1, seed in Appendix B.2 and general bound in Appendix G.2](https://arxiv.org/html/2611.17216v1) · [Earlier Atlas nine-party construction](https://github.com/facebookresearch/atlas-lean/blob/223d8bc0879b8ddd5b5c935ffe2a3a35f6e0b86d/Atlas/FC/OpenQuantumProblem35_ame_9_10_open_solution.lean#L1416)

## Comparison with Pandya, arXiv:2611.17216v2

Corollary II.2 gives a sufficient condition for every odd party count. At 19 parties it reads $q\ge 2^{17}=131{,}072$. Theorem II.3 gives additional explicit thresholds at 9, 11, 13, 15 and 17 parties. Corollary II.4 classifies the nine-party row for integer dimensions $d\ge2$. Theorem II.6 and the length-18 seed in Appendix B.2 already provide the ingredients for the following deduction. Tensor its rank-64 projector state with a maximally mixed qubit. The resulting rank-128 state is nine-uniform. The rank criterion then gives the sufficient condition $q\ge128$ at 19 parties, whose first allowed odd prime power is 131. The range $q\ge131{,}072$ overlaps the general corollary. For $128\le q<131{,}072$ the argument supplies an explicit deduction beyond that corollary's displayed bound. The optimal threshold and priority across the literature remain undetermined. [Pandya, §§II.2–II.5 and Appendix B.2](https://arxiv.org/html/2611.17216v2)

In set notation, let $S$ be the OQP 35 set of all admissible parameter pairs. The result here is
$$
\{(19,2q) \mid q \text{ an odd prime power},\ q\ge128\} \subseteq S.
$$
The full Lean target is an equality identifying $S$ on every input, including pairs outside this family. For instance $(2,2)$ already belongs to $S$ via the Bell state. An exact construction at $(19,262)$ and a restricted exclusion at $(8,4)$ leave that equality unresolved. [Upstream Lean statement](https://google-deepmind.github.io/formal-conjectures/src/FormalConjectures/OpenQuantumProblems/%C2%AB35%C2%BB/)

## How far 128 is from the rank lower bound

Let μ₁₉ be the minimum rank of any nine-uniform density matrix on 19 qubits. Applying the arbitrary-spectrum LP in Appendix F.2 gives **19 ≤ μ₁₉ ≤ 128**. The explicit mixture below has rank 128 and supplies the upper bound. Optimality remains open. At proposed rank 18, eleven nonnegative integer multiples of primitive inequality rows sum to the constant −21,168,128. Every variable coefficient cancels. At rank 19 all inequalities have an exact rational feasible enumerator. It does not supply a density matrix. Monotonicity in the rank bound makes 19 the strongest lower bound from these inequalities. The optimal number of branches in this coupling could lie anywhere consistent with these bounds. For a stabilizer projector its rank must also be a power of two.

The LP search reproduced the published boundaries at N = 9, 13, 15 and 17. The standalone checker rebuilds the N = 19 transforms by polynomial multiplication and verifies both certificates using standard-library fractions. Run `python3 verify_rank19.py` in this directory. The Lean result in this report covers the finite-field partial-trace counting identity. The rank certificates have an independent rational-arithmetic check. [LP code](rank_bound.py) · [Certificates](rank19-lp.json) · [Independent checker](verify_rank19.py) · [Pandya, Appendix F](https://arxiv.org/html/2611.17216v2#A6)

## Qubit branches

Use the 12 independent commuting binary Pauli generators of the length-18 code in equation (13) of the preprint and append an identity at site 19. In the certificate, bit $i$ encodes $X_i$ and bit $32+i$ encodes $Z_i$, starting at $i=0$. Use the Hermitian single-site representative $Y$ for a site carrying both bits and choose the positive sign for each listed generator. Their simultaneous $+1$ projector $P$ has rank $2^{19-12}=128$. Exact enumeration of the group gives the following distribution by the number of occupied sites.

| Weight | 0 | 10 | 12 | 14 | 16 | 18 |
|---|---:|---:|---:|---:|---:|---:|
| Number of words | 1 | 378 | 1,188 | 1,620 | 891 | 18 |

On tracing out the complement of any nine sites, only the identity in the Pauli expansion of $P/128$ survives. The resulting marginal is $I/2^9$. Choose the orthonormal basis $u_a$ of the range by assigning the seven extra commuting generators in the certificate the signs $(-1)^{\mathrm{bit}_j(a)}$, with $0\le a<128$ and $j$ in list order. This specifies one-dimensional joint eigenspaces. Fix each vector's phase by making its first nonzero computational coordinate positive. [Integer generator and basis data](result.json)

## Field branches and the state

Fix 19 distinct nonzero evaluation points $t_i$ in $\mathbb F_q$ and inject the 128 binary branch labels into distinct elements $c_a$ of the field. For $q=131$ take $t_i=i$ and $c_a=a$. Define

$$
v_a=q^{-9/2}\!\sum_{b_1,\ldots,b_9\in\mathbb F_q}
 |f(t_1),\ldots,f(t_{19})\rangle,\qquad
 f(t)=c_a+\sum_{j=1}^9 b_jt^j,
\qquad
\Psi=128^{-1/2}\sum_{a=0}^{127}u_a\otimes v_a .
$$

Group one qubit and one $q$-level register into each physical party. For any nine parties $A$, their ten-site complement identifies a degree-at-most-nine polynomial uniquely. Thus every off-diagonal term between different polynomials vanishes on tracing out that complement, including every cross term with different branch labels. For a fixed constant $c_a$, evaluation on the nine selected sites is a bijection from the nine remaining coefficients. Its determinant is the product of the nine nonzero evaluation points times their Vandermonde determinant. It follows that $\operatorname{Tr}_{A^c}|v_a\rangle\langle v_b|=\delta_{ab} I/q^9$. In particular the branches are normalized. Combining this identity with the qubit projector gives

$$
\operatorname{Tr}_{A^c}|\Psi\rangle\langle\Psi|
=\operatorname{Tr}_{A^c}(P/128)\otimes I/q^9
= I/(2q)^9 .
$$

This proves the AME condition on every nine-site set. Smaller marginals follow by tracing out more sites. The original checker tested the retained nine-point determinant on all 92,378 choices. The current checker also tests all 92,378 complementary ten-point Vandermonde determinants modulo 131 and exhausts the binary group. The nine-point determinant certifies uniform diagonal entries. The ten-point determinant guarantees the uniqueness that removes the off-diagonal entries. The proof with arbitrary distinct field points covers the entire stated family. The calculation verifies the ingredients in this proof and never allocates a $262^{19}$ vector. [Reproduction code](search.py) · [Exact counts](result.json)

The Lean lemma `NineteenPartyCut.traced_entry` proves the unnormalized field branch count: its value is one for identical rows and zero otherwise. Here a row records the constant branch label and the nine retained values; a column records the ten complementary values. The lemma uses polynomial interpolation at ten distinct nodes in each register. Normalizing each field branch multiplies these counts by $q^{-9}$. This file formalizes the field factor; the binary projector and assembly of the full AME state are proved above. Checked with Lean 4.33.1 and the project Mathlib, using `propext`, `Classical.choice` and `Quot.sound`. [Lean source](PolynomialCut.lean)

## Why the same branch cancellation fails at eight ququarts

Split each ququart into two qubits and write a candidate as $\sum_a\sqrt{p_a}\,u_a\otimes v_a$, using normalized eight-qubit vectors in each layer and $p_a>0$. Assume that the $v$ layer alone makes all transitions $\operatorname{Tr}_{A^c}|v_a\rangle\langle v_b|$ vanish for $a\ne b$ on **every** four-site set. This hypothesis includes both sides of each balanced cut. Let $M_a$ be the balanced flattening of $v_a$. Vanishing on the opposite side gives $M_a^\dagger M_b=0$, hence the ranges of the $v_a$ marginals on $A$ are mutually orthogonal. Vanishing on $A$ leaves a sum of products of branch marginals. If that sum were proportional to the identity, projecting onto the support of the $a$-th $v$ marginal on $A$ and tracing that support would force the $u_a$ marginal on $A$ to be $I/16$. This must hold for every four-site set, so every $u_a$ would be an AME(8,2).

Such a qubit state is impossible directly by dimension. Apply all distinct weight-at-most-two Pauli words to it. The inner product of two different outputs would be zero, since their relative Pauli is nonidentity on at most four sites. This would give $1+3\cdot8+9\binom82=277$ mutually orthogonal vectors in dimension 256. Thus an eight-ququart solution cannot have a decomposition of this type that removes all cross terms on one qubit layer. This argument concerns a two-layer decomposition, distinct from conditioning on the first ququart of a seven-site graph. The unrestricted AME(8,4) question stays open. [Current formal problem statements](https://google-deepmind.github.io/formal-conjectures/src/FormalConjectures/OpenQuantumProblems/%C2%AB35%C2%BB/)

## Orthogonality counting with both qubit layers

A ququart Pauli label is a pair of qubit Pauli labels, giving an alphabet of size 16 per site after ignoring phases. If an AME(8,4) existed, two distinct error words acting on it would yield orthogonal vectors whenever their Hamming distance was at most four. Their relative Pauli would then be traceless and supported on at most four sites.

The largest family in which *every* pair meets this distance condition has exactly $16^4=65{,}536$ elements. Identify the alphabet with $\mathbb F_{16}$ and evaluate all polynomials of degree at most three at eight distinct field elements. The evaluation code has dimension four and minimum distance at least five by the root bound. Two words from the same coset therefore cannot belong to our family. There are $16^4$ cosets. Equality is attained by using arbitrary labels on four fixed sites and identities on the rest. The Hilbert space also has dimension $4^8=65{,}536$. Thus the AME marginal rule alone cannot produce a dimension contradiction by counting any one such family of Pauli error vectors. Orthogonality inferred using additional information is outside this argument. This is a classical code on *error labels*. It does not construct an eight-ququart state.

## Other searches and scope

Shortening the same 18-site seed after restricting one site to a fixed Pauli axis gives eleven generators on 17 sites. In the three six-site block representatives tested, no commuting logical coset extends this subgroup while maintaining minimum weight nine. On 18 sites no nontrivial commuting logical coset has minimum weight nine, so attaching a single new generator with a Pauli on site 19 in this extension failed. These tests concern this seed and extension rule.
