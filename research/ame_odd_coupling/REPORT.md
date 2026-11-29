# A nineteen-party family from a qubit mixture and polynomial evaluations

For every odd prime power $q\ge128$, the following formula constructs an $\mathrm{AME}(19,2q)$ pure state. At $q=131$ this gives $\mathrm{AME}(19,262)$. This is a deduction from a published coupling and a published classical code. We have not established historical priority for these parameter pairs. The November 2026 preprint gives specific thresholds through 17 parties and a general sufficient threshold of $2^{17}$ at 19 parties. [Coupling proposition II.1, seed in Appendix B.2 and general bound in Appendix G.2](https://arxiv.org/html/2611.17216v1) · [Earlier Atlas nine-party construction](https://github.com/facebookresearch/atlas-lean/blob/223d8bc0879b8ddd5b5c935ffe2a3a35f6e0b86d/Atlas/FC/OpenQuantumProblem35_ame_9_10_open_solution.lean#L1416)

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

This proves the AME condition on every nine-site set. Smaller marginals follow by tracing out more sites. The checker tests the field determinant modulo 131 on each of the 92,378 nine-site sets and exhausts the binary group. The calculation verifies the ingredients in this proof and never allocates a $262^{19}$ vector. [Reproduction code](search.py)

## Why the same branch cancellation fails at eight ququarts

Split each ququart into two qubits and write a candidate as $\sum_a\sqrt{p_a}\,u_a\otimes v_a$, using normalized eight-qubit vectors in each layer and $p_a>0$. Assume that the $v$ layer alone makes all transitions $\operatorname{Tr}_{A^c}|v_a\rangle\langle v_b|$ vanish for $a\ne b$ on **every** four-site set. This hypothesis includes both sides of each balanced cut. Let $M_a$ be the balanced flattening of $v_a$. Vanishing on the opposite side gives $M_a^\dagger M_b=0$, hence the ranges of the $v_a$ marginals on $A$ are mutually orthogonal. Vanishing on $A$ leaves a sum of products of branch marginals. If that sum were proportional to the identity, projecting onto the support of the $a$-th $v$ marginal on $A$ and tracing that support would force the $u_a$ marginal on $A$ to be $I/16$. This must hold for every four-site set, so every $u_a$ would be an AME(8,2).

Such a qubit state is impossible directly by dimension. Apply all distinct weight-at-most-two Pauli words to it. The inner product of two different outputs would be zero, since their relative Pauli is nonidentity on at most four sites. This would give $1+3\cdot8+9\binom82=277$ mutually orthogonal vectors in dimension 256. Thus an eight-ququart solution cannot have a decomposition of this type that removes all cross terms on one qubit layer. This argument concerns a two-layer decomposition, distinct from conditioning on the first ququart of a seven-site graph. The unrestricted AME(8,4) question stays open. [Current formal problem statements](https://google-deepmind.github.io/formal-conjectures/src/FormalConjectures/OpenQuantumProblems/%C2%AB35%C2%BB/)

## Other searches and scope

Shortening the same 18-site seed after restricting one site to a fixed Pauli axis gives eleven generators on 17 sites. In the three six-site block representatives tested, no commuting logical coset extends this subgroup while maintaining minimum weight nine. On 18 sites no nontrivial commuting logical coset has minimum weight nine, so attaching a single new generator with a Pauli on site 19 in this extension failed. These tests concern this seed and extension rule.
