# Optimizing all complex coefficients on specified graph-label supports

The smallest loss in each family below is **exactly 3/35**. The statements concern specified supports or bases. A general seven-site state can have nonzero amplitudes on all 16,384 graph labels. The original existence problem remains open in this investigation. [Original problem](https://oqp.iqoqi.oeaw.ac.at/existence-of-absolutely-maximally-entangled-pure-states)

| Domain | Scope of exact result |
|---|---|
| Eight labels in an affine binary three-dimensional space | All 26,167,664,835 direction spaces, all 2,048 translates each, all normalized complex reference-by-label amplitudes. The result holds for the published seven-site seed and for all 24 AME seeds in the GF(4)-circulant construction tested here. |
| Four labels chosen without a linear closure condition | Every four-element support in the original basis and each of 32,766 transformed bases per seed, with arbitrary reference amplitudes. Bases and translated supports can describe equivalent states. |
| Independent balanced partners for the four published sheets | Each of the four original labels may be paired with any of the 16,384 labels independently, giving $2^{56}$ ordered choices. Relative phases and the weights of the four sheets are unrestricted. Mixing within each external pair is balanced. |
| Sixteen labels extending the earlier target-cut repair | All 2,047 binary four-dimensional spaces containing $\langle1761,3506,1466\rangle$, and their translates. Arbitrary complex amplitudes. Integer-checked lower bounds cover 1,044 spaces directly and 1,003 by rational dual certificates. |

## Eight labels suffice for an exact spectral optimization

Let $W$ be a binary three-dimensional space of seven-site graph labels. Any pure state on the four-level reference and the eight-dimensional span of these labels is described, for purposes of the loss, by a positive trace-one matrix $\sigma$ on that span with rank at most four. Conversely every such matrix has a purification on this reference. Compute each cut purity on the side containing four physical sites and excluding the reference.

For each such four-site set, $256\operatorname{Tr}\rho^2-1$ is the sum of the squared nonidentity Pauli expectations. In a binary graph basis a physical Pauli acts by a shift $d$ of the label and a linear sign. If the shift is outside $W$ its compression vanishes. Within $W$ its compression is a three-qubit Pauli up to phase. Count physical nonidentity strings across the 35 sets with multiplicity and call their counts $n_P$, including $n_I$ for those that restrict to the identity. Then

$$
35L=n_I+\sum_{P\ne I} n_P\,|\operatorname{Tr}(\sigma P)|^2.
$$

The squared expectations sum to $8\operatorname{Tr}\sigma^2-1\ge1$. The lower bound $n_I+\min_{P\ne I}n_P$ is attained by the rank-four density $(I+P)/8$ for a minimizing Hermitian Pauli. This proves that testing logical Pauli eigenspaces covers the full continuous minimum, including unequal reference probabilities. Translating $W$ is a product of local physical Z operators and preserves the loss.

## Exhausting the direction spaces

There are $(16383\cdot16382\cdot16380)/(7\cdot6\cdot4)$ distinct direction spaces. To test their Pauli eigenspaces jointly, we use the three-site erasure tables. For a triple $E$ of seven-site particles and shift $d$, the table records the unique $X$ mask $x_E(d)$ of a Pauli on $E$ with that shift, if one exists. Uniqueness holds because each seed is AME(7,4). Let $h_d$ count the triples that reach shift $d$. [Construction of the tables](../erasure_subspaces/frames.py)

A diagonal Pauli eigenspace gives four ordinary labels in a binary affine plane. A nondiagonal Pauli has a nonzero shift $t$. It pairs labels $l,l\oplus t$. Use the transversal on which the lowest set bit of $t$ is zero. A complete eigenbasis for the paired labels consists of sheets

$$
u_{l,k}=\big(|l\rangle+(-1)^k\xi|l\oplus t\rangle\big)/\sqrt{2},\qquad
\xi\in\{1,i\}.
$$

For fixed $t$ and $\xi$ the labels $(l,k)$ form a 14-bit vector space. On any eight-label parent $W$, its logical Pauli specifies a two-dimensional plane in the quotient by $t$ and a linear sign choice on that plane. Conversely, every such plane and sign choice gives the required eigenspace. A common sign flip or translation is equivalent by a product of physical Pauli operators. In the quotient encoding the bit vacated by $t$ stores $k$. Requiring the four labels to project to four distinct quotient labels implements exactly this enumeration.

For $f_l=\sum_{E\text{ reaching }l}(-1)^{x_E(l)\cdot t}$, the pair cost for encoded difference $(l,k)$ is

$$
H(l,k)=\tfrac12\left[h_l+h_{l\oplus t}+(-1)^k(f_l+\xi^2 f_{l\oplus t})\right].
$$

This is the sum of squared Pauli transitions on triples, including identity. It follows by expanding a two-label sheet: a Pauli can connect two sheets only at the two indicated shifts. The within-sheet diagonal excess is $g=H(0,0)-35$. For a plane with nonzero differences $a,b,a\oplus b$, the exact unaveraged cost is $g+H(a)+H(b)+H(a\oplus b)$. Every summand is nonnegative. The enumeration discards frames with $g>3$, discards differences already over budget, and checks the remaining planes in order of cost to avoid duplicates. In the untransformed basis $H=h$ and $g=0$.

The C++ enumerator finds no score 0, 1 or 2 in any of the three seed representatives and supplies witnesses for 3 in all three. The GF(4)-circulant edge weights have 64 possible triples. Of these, 24 give AME(7,4) and split into orbits of sizes 18 and 6, represented by $(1,1,2)$ and $(1,2,3)$. Multiplying the seven site indices by 2 modulo 7 cyclically permutes the three edge distances. Relabeling every local field coordinate by a nonzero scalar and/or Frobenius generates all permutations of the three nonzero weights in the trace phase. These operations preserve the optimum. [Search](enumerate.cpp) · [Counts, exact witnesses and cross-checks](results.json)

## Four unrelated labels and unequal weights

In each of the paired bases we also allowed any four labels, including sets with no plane structure. These are stabilizer bases: an invertible binary label transformation isolates the $t$ bit and the real or imaginary superpositions choose its X or Y eigenbasis. Their stabilizer generators are tensor products of single-site Paulis. Twirling the seven-site density over their products removes off-diagonal entries in this basis. Convexity of each complementary four-site purity ensures the twirl cannot increase the objective. Because the support contains only four labels, the twirled matrix still has rank at most four and admits a purification. Thus optimizing four probabilities suffices even if all original reference amplitudes are complex and unrestricted.

Let $H_{ij}=H(a_i\oplus a_j)$ off the diagonal, $H_{ii}=35+g$, and $p_i$ be the label probabilities. Then $35L=4p^THp-35$. This matrix is positive semidefinite since its entries are summed Hilbert–Schmidt inner products of complementary marginals, times 64. At uniform weights the score is $g+m/2$ with $m=\sum_{i<j} H_{ij}$. The following bound ensures that pruning at uniform cost 3 loses no improvement due to reweighting.

Put $D=\sum_i(p_i-1/4)^2$. For every pair, $p_ip_j\ge1/16-\sqrt D/4-D/2$ by Cauchy–Schwarz on the two coordinates within the zero-sum deviation vector. When $g\le3$ and $m\ge m'=7-2g$, retain just $m'$ of the nonnegative integer edge units. Then

$$
35L\ge g+m'/2+(140+4g-4m')D-2m'\sqrt D
\ge g+m'/2-\frac{m'^2}{140+4g-4m'}>3
$$

for $g=0,1,2,3$. For $g>3$ the within-sheet diagonal bound is already sufficient. Thus we need to inspect only quadruples with $m\le6-2g$. Translating a vertex of minimum weighted degree to zero ensures the sum of its three incident costs is at most $m/2$. The checker enumerates all surviving quadruples and verifies that every one has constant weighted degree. Positive semidefiniteness of $H$ then makes the uniform distribution optimal. The per-seed family has $(1+2\cdot16383)\binom{16384}{4}$ basis/support specifications before removing equivalent descriptions. [Surviving edge patterns](results.json)

## Four independently chosen partners

Let $C=\{0,1761,3506,2899\}$. The original graph has $h_d\ge1$ everywhere and $h_d\ge3$ outside $C$. Choose a partner for each original label independently. Sheets wholly inside $C$ may even be arbitrary normalized vectors in its span. An external sheet has one label in $C$ and one label in a distinct coset, with equal absolute amplitudes and an arbitrary relative phase. Allow arbitrary reference probabilities $p_i$.

If at most one external coset occurs, all amplitudes fit in an eight-label affine support. Otherwise group sheets by their external coset, with internal sheets forming a separate group. Two sheets from distinct external groups have four distinct cross differences: one inside $C$ and three outside. Each possible Pauli shift connects at most one pair of endpoints, so the phases drop out and the scaled pair cost is at least $(1+3+3+3)/4=5/2$. For an internal sheet and an external one the two halves of the cross differences belong to different cosets, giving a lower bound $(1+3)/2=2$.

Separate whole groups into two sides of sizes $r$ and $4-r$. If the group sizes are 3 and 1, both groups are external and the between-group bound is $b=5/2$. Every other allowed partition admits a 2:2 split with $b\ge2$. If the first side has reference probability $q$, the diagonal marginal bound and the between-group pairs give

$$
35L\ge140\left(\frac{q^2}{r}+\frac{(1-q)^2}{4-r}\right)-35+8bq(1-q).
$$

Its minimum is $18/5$ on the 1:3 split and 4 on the 2:2 split. Hence using two genuinely distinct external cosets in this balanced construction strictly increases the loss above 3/35. The original state attains the overall minimum. [Rational bounds and independent Gaussian-integer transition checks](independent_pairs.py) · [Results](independent-pairs.json)

## Exact certificates on sixteen labels

Extend the base plane by the previously studied cut-repair displacement 1466, then by **any** further independent label. This gives 2,047 four-dimensional binary spaces. In the complementary Pauli expansion above use logical dimension 16. The nonidentity squared expectations $s_P$ now sum to at least 3 and each lies in $[0,1]$. Adding the three cheapest nonidentity coefficients to $n_I$ certifies $35L\ge3$ on 1,044 of these spaces. Each space contains the original candidate.

For the other 1,003 spaces we used a linear program to propose rational dual certificates. For every logical Pauli $P$, rank at most four and Cauchy–Schwarz applied to $\sqrt\sigma P\sqrt\sigma$ give $s_P\le4\operatorname{Tr}(\sigma P\sigma P)$, equivalent to $4s_P\le\sum_Q(-1)^{[P,Q]}s_Q$. For anticommuting $P,Q$, $s_P+s_Q\le1$. For commuting $P,Q$, $s_P+s_Q\le1+s_{PQ}$. To see the latter, choose signs so that their means $u,v$ are nonnegative. Their joint distribution gives $\langle PQ\rangle\ge u+v-1$. When $u+v\le1$ the bound follows at once; otherwise $u^2+v^2-1\le(u+v-1)^2$.

Every surviving LP certificate is a nonnegative rational combination of these inequalities, with $s_I=1$ and box bounds. A second verifier recomputes the physical coefficients, checks each certificate using integer arithmetic, and confirms the exact minimum **3/35 in all 2,047 spaces**. Before certification we also used two complex-amplitude optimization starts on each of the 1,003 spaces. Their best independently measured $35L=2.9999999999999347$ illustrates the roundoff at this scale. [Numerical checks](extensions.json) · [Rational certificates](rank-four-lp.json) · [Independent integer verifier](verify_certificates.py)

## A minimizing state with zero transition blocks

For the second graph $(1,1,2)$ take $t=891$, $\xi=i$ and encoded labels $(0,3290,14258,15208)$ in reference order. All **six unordered sheet pairs have zero transition blocks on every triple**. Each of the four sheets has diagonal excess $g=3$. Dense integer Gram matrices give three defective cuts, 1236, 1468 and 1567, each with 128 equal nonzero Schmidt probabilities of $1/128$. The other 32 cuts, including 1247, are perfect. This is a different cut-rank pattern from the published state with one rank-64 cut. Its mean loss is the same. In the supplied NPZ, divide the tensor `real + 1j*imag` by the square root of `normalization_squared`. [State vector](circulant-optimum.npz) · [All cut scores](results.json)

## Reproduction

Run from this directory using Python, NumPy, SciPy, and a C++20 compiler. The last command checks the saved 16-label certificates independently of the LP solver.

```sh
OPENBLAS_NUM_THREADS=1 python3 check.py
OPENBLAS_NUM_THREADS=1 python3 independent_pairs.py
OPENBLAS_NUM_THREADS=1 python3 extensions.py > extensions.json
OPENBLAS_NUM_THREADS=1 python3 rank_four_lp.py > rank-four-lp.json
OPENBLAS_NUM_THREADS=1 python3 verify_certificates.py
```

## Applying the same inequalities on the unrestricted physical space

A seven-site marginal of a hypothetical AME(8,4) has rank four and maximally mixed four-site marginals. On the full seven-ququart Pauli space set the squared expectations at weights zero through seven to $(1,0,0,0,0,1/50625,11/759375,7/455625)$. The reduced-state purity identities follow by counting the Pauli words at each weight. The assignment satisfies every box, pair and rank-four inequality used above, in this unrestricted Pauli-square relaxation. Its objective is exactly zero. An independent rational calculation evaluates the character transform using $(1-z)^w(1+15z)^{7-w}$ for each test weight $w$. This feasible point rules out proving a positive global lower bound from just these inequalities. Realizing all these squared expectations in a single density matrix is a separate constraint. [Exact checker](unrestricted_relaxation.py)
