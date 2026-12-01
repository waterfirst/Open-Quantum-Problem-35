# Four seven-site codewords and the cost of their interference

## What the supplied audit establishes

The supplied archive `OQP35_erasure_audit.zip` has SHA-256 `ebc1bf8046b7b0a1d3f4e1b7efb4814f8bec508af58e0c366123bd661813f3cf`. Its full-support sign vector is byte-identical to the repository vector (SHA-256 `87fd1330ee49a89793a496f49e5e9bb5271e70db729c405354e62b7e5953d11e`). We ran the supplied script and compared its complete JSON with the archived result. We also implemented the dense block calculation independently. [Independent checker](frames.py) · [Results](frames.json)

Use site 1 as the reference $R$ and write the normalized state as $\sum_a\sqrt{p_a}|a\rangle_R|u_a\rangle$. Let $E$ run over the 35 triples of the other seven sites. Write $X_E(u,v)=\operatorname{Tr}_{E^c}|u\rangle\langle v|$, where the complement is within the seven sites. At the published graph $p_a=1/4$. Every one of the 140 within-sheet matrices equals $I_{64}/64$. All 12 ordered off-diagonal blocks vanish on 34 triples. On $E=247$ all 12 have squared Hilbert–Schmidt norm $1/64$. Each is weighted by $1/4$ in the full four-site reduced state. This accounts for the entire cut penalty of 3 and mean loss of 3/35. Every exact eight-party solution requires 35 such four-by-four block matrices to be ideal. The existence result for seven-party states alone does not construct the required code subspace. [Original problem](https://oqp.iqoqi.oeaw.ac.at/existence-of-absolutely-maximally-entangled-pure-states) · [Quantum MDS codes and entangled subspaces](https://arxiv.org/abs/1907.07733) · [Seven-party existence classification](https://arxiv.org/abs/2608.01011)

## A lower bound against arbitrary partners

For each triple use all $4^6$ phase-free Hermitian binary Pauli strings on its six qubits, identities included. Repeated strings on different triples are counted with their multiplicities. Define a positive operator on the **whole** seven-site space,

$$
K_u=\sum_E\sum_{P\text{ on }E}|Pu\rangle\langle Pu|,\qquad
c(u,v)=\langle v|K_u|v\rangle=64\sum_E\|X_E(u,v)\|_F^2.
$$

The equality follows from orthogonality of the Pauli basis on a 64-dimensional subsystem. In particular $c(u,v)=c(v,u)$. For one graph sheet $u$, each $Pu$ is a graph-basis vector up to phase. Thus $K_u$ is diagonal in a complete orthonormal basis. Its eigenvalues count how many triples can generate a given label difference. At the published graph the minimum eigenvalue is 1 with multiplicity three, attained at labels 1761, 2899 and 3506 relative to label zero. These are precisely the other three published sheets. Every normalized complex partner has $c(u,v)\ge1$. If three orthonormal partners simultaneously attain 1, they span this three-dimensional eigenspace. In an exact eight-party AME each conditional sheet would instead need at least three mutually orthogonal partners in the kernel of its frame. These statements survive local site unitaries and permutations because they preserve the sum of partial-trace norms.

This also constrains a **strict improvement**, even for unequal reference probabilities. For any conditional states, the diagonal purities are at least $1/64$. Summing the diagonal blocks and their cross terms yields

$$
35L\ \ge\ 35\left(4\sum_a p_a^2-1\right)
       +8\sum_{a<b}p_ap_b\,c(u_a,u_b).
$$

If any three of the four sheets have $K_{u_a}\succeq I$, each of the six pairs costs at least 1, including the pairs with the unrestricted fourth sheet. The right-hand side is at least $136\sum_a p_a^2-31\ge3$. Thus changing one sheet of the original quartet cannot improve 3/35, even when one also changes the weights. The same holds if three sheets are individually chosen from any of the positive-frame families checked below, including independent local basis rotations of each. An unrestricted improvement requires at least one pair with $c(u,v)<1$ and hence **two** conditional states with frame minimum below 1. This is a necessary test. It does not assert the existence of such an improving quartet.

## Changing the code subspace

**Exact four-sheet experiment.** Let $a$ run over the four original labels, which form a binary plane. Pair each label with $a\oplus t$ and take the normalized sheet $(|a\rangle+ i^{k_a}|a\oplus t\rangle)/\sqrt{2}$, with an independently chosen $k_a$ in 0 to 3. All four sheets remain orthonormal. Every allowed $t$ is outside the original plane, so the new space differs from it. All 16,380 displacements and 256 phase assignments give 4,193,280 parameter settings. The exact minimum is 3/35, attained at 210 settings. No setting fully repairs 1247. The best possible exceptional cut penalty is 1. At that penalty the best overall loss is **5/35**. With $t=1466$ and four phases $i$, four of the twelve cross blocks remain. The four additional defective cuts are 1358, 1458, 1567 and 1578, each of penalty 1. Settings related by a symmetry may repeat physical outcomes. [Search and dense Gaussian-integer verification](paired_labels.py) · [Exact results](paired-labels.json)

For the exact enumeration a Pauli on $E$ with label shift $d$ and binary $X$ mask $x$ acts on graph label $a$ by translation and a sign $(-1)^{x\cdot a}$, up to a label-independent phase. Each triple has 4096 distinct shifts. For the pair of sheets $a,b$, set $d=a\oplus b$ and $\xi_a=i^{k_a}$. Only shifts $d$ and $d\oplus t$ contribute. Their squared matrix elements are $(1+s\operatorname{Re}(\bar\xi_a\xi_b))/2$ and $(1+s\operatorname{Re}(\xi_a\xi_b))/2$, respectively, with $s=(-1)^{x\cdot t}$ taken from the corresponding Pauli. For equal weights, summing these over all triples and ordered pairs and dividing by 4 gives $35L$ when identity Paulis are omitted. The script checks the winning scores independently using all 35 dense four-by-four block Grams.

**Continuous sheet families.** We tested the anchors $u=\cos\theta|0\rangle+\xi\sin\theta|t\rangle$ that remain exact AME(7,4) for all angles, choosing $\xi=1$ or $i$. If a triple contains the shift $t$, the sign $(-1)^{x\cdot t}$ must equal $-\xi^2$ for its Pauli expectation to vanish identically. Checking all triples leaves 1,155 displacements for the original graph and 1,071 for a second graph with GF(4)-circulant edge weights $(1,1,2)$. All 64 triples of circulant edge weights were also tested at the original graph angles. Exactly 24 give AME(7,4) graph states, each with frame minimum 3. [Graphs and spectra](frames.json)

For a fixed allowed displacement let $h_l$ count occurrences of shift $l$, and $f_l$ be their sum of signs $(-1)^{x\cdot t}$. The frame couples only $l$ and $m=l\oplus t$. The lower eigenvalue of this two-by-two block is

$$
\tfrac12\big[h_l+h_m-\sqrt{(1-w)(h_l-h_m)^2+w(f_l+\xi^2 f_m)^2}\big],
\qquad w=\sin^2(2\theta).
$$

The smallest value occurs at $w=0$ or 1. An integer check covers every angle on the 2,226 tested families. All have $K_u\succeq I$, including their intermediate complex superpositions. The minimum over angles equals 1 for all 1,155 original families. For the second graph it equals 1, 2 and 3 on 133, 735 and 203 families respectively. [Exact verifier](sheet_arcs.py) · [Results](sheet-arcs.json)

**Continuous four-dimensional subspaces.** In spans of 8, 16 or 32 graph labels from each of the two seven-site graphs we varied four orthonormal complex codewords by QR parameterization. The objective sums squared matrix elements of triple Paulis on the code space. We used 12 restarts per graph and size (72), with a finite-difference gradient check and dense partial-trace cross-checks. The best values on the published and second graphs matched 3/35 and 9/35 to floating precision. In 27 additional runs we gave the entire 1247 defect a weight of 4, 16 or 64. The smallest 1247 cut penalty was approximately 0.00178064 (0.00157222 from cross blocks and 0.00020842 from diagonal errors). That state had **overall loss 0.49391497**. Each weighted result includes all 35 scores, the spin moments, and the maximum cross-block error. These numerical runs certify no minimum for the unrestricted family. [Optimizer and independent dense check](search.py) · [Run data](search.json)

## Spin moments as a filter

With the low bit of each ququart as the electron spin, $C=\mathbf S_{\rm tot}^2$ has eigenvalues $0,2,6,12,20$. An exact AME satisfies $\langle C\rangle=6$, $\langle C^2\rangle=57$. Taking the expectation of $(C-2)(C-12)$ gives $-3$ and hence $p_2\ge1/8$. Taking the expectation of $C(20-C)$ gives 63 and hence $p_2\le3/4$. Both limits occur in the probability polytope of the two moments. Since $p_2<1$ and the mean equals the $S=2$ eigenvalue, there must also be weight both below and above $S=2$. A normalized pure state with an exact AME would therefore need at least three distinct spin sectors. On the published candidate the exact sector probabilities for $S=0,1,2,3,4$ are $(14,84,100,49,9)/256$. Its moments already equal 6 and 57. [Exact spin check and all four probability vertices](spin_moments.py) · [Output](spin-moments.json)

For a search for strict improvement a safe rejection test must allow nonzero moment deviations. Let $m_1=\langle C\rangle$ and $m_2=\langle C^2\rangle$. The following applies to arbitrary normalized pure states in this encoding:

$$
L\ge \frac{(m_1-6)^2}{98}+\frac{(m_2-17m_1+45)^2}{55125}.
$$

To derive it, expand the mean purity loss in squared nonidentity Pauli expectations. Averaging over all 70 four-site subsets gives the same mean as 35 complementary cuts. A given weight-two term occurs in 15 of the 70 subsets, and a weight-four term occurs once. Write $D_{ij}=\sum_\alpha\sigma_i^\alpha\sigma_j^\alpha$. Then $C-6I=\frac12\sum_{i<j}D_{ij}$, with 84 distinct Pauli coefficients of magnitude 1/2. The Pauli multiplication rule gives $C^2-17C+45I=\frac12\sum D_{ij}D_{kl}$ over disjoint unordered pairs of edges. On each four-site support there are three all-equal Pauli-axis strings of coefficient 3/2 and 18 strings with two distinct axes of coefficient 1/2. The two coefficient vectors have disjoint weights. Applying Cauchy–Schwarz on each weight gives the stated denominators. A floor of at least 3/35 rules out strict improvement. A floor of zero sends the state on to the full cut test.

Finally, the cross blocks are basis dependent. A four-dimensional Walsh transform on site 1 of the published state makes all twelve exceptional cross blocks vanish. Its four diagonal blocks then describe conditional three-site states of rank 16, and the cut penalty stays 3. The worthwhile target is simultaneous improvement of the cross blocks, the within-sheet marginals and the 35-cut loss. [Exact reference-basis check](frames.py)

## Reproduction

From this directory with NumPy and SciPy available, each command writes its result as JSON to standard output.

```sh
python3 frames.py
python3 spin_moments.py
OPENBLAS_NUM_THREADS=1 python3 paired_labels.py
OPENBLAS_NUM_THREADS=1 python3 sheet_arcs.py
OPENBLAS_NUM_THREADS=1 python3 search.py
```

## A local-basis comparison at equal loss

Two eight-ququart candidates can both have one defective cut with purity excess 3/256, 34 maximally mixed cuts and mean loss 3/35. A phase test distinguishes the public graph and the numerical defect-3 candidate shared by Palash Pandya. The comparison is numerical and gives evidence that they lie in different local-unitary and party-permutation orbits. The author's attachment is needed to rerun its side of the comparison.

On each side of the exceptional cut, flatten the four-party marginal in single-site operator space versus the other three sites. For these inputs the four leading operator singular values are 1/16. Their local span is the full diagonal algebra in a recovered basis. The checker diagonalizes a generic Hermitian element and verifies that the marginal lies in the resulting diagonal operator span at each site. In the ideal algebra the four minimal projectors determine the basis up to phases and permutations. In that basis the state occupies a 64-by-64 block of modulus 1/64. On either side its support consists of quadruples of two-bit symbols with XOR zero, after sitewise relabeling.

Split a half into two pairs. For a fixed nonzero symbol s, add s to both digits of the first pair (shift u) or both digits of the second pair (shift v). On the block of unit phases h compute h(x)h(x+u+v) times the conjugate of h(x+u)h(x+v), keeping the opposite half fixed. Every single-site phase cancels. All permutations of four symbols are affine maps over F₂². Preservation of the parity support forces the same invertible linear part on all four sites, as seen by shifting two digits by the same s. Thus relabeling permutes s simultaneously and translations change only the base point. We test every base point, all three symbols and the three pairings on each half. Count pairings whose rectangle is uniformly +1. The unordered pair of counts survives exchange of the halves and arbitrary party relabeling in the ideal model.

| Input | Positive pairings on the two halves | Norm outside the recovered support |
|---|---|---:|
| Public graph | {1,1} | 8.8 × 10⁻¹⁶ |
| Pandya defect-3 vector | {1,3} | 1.95 × 10⁻⁸ |

A second calculation after eight local unitary changes and a site permutation reproduced both signatures. The maximum deviation of the tested rectangle phases from their assigned signs was below 2 × 10⁻¹⁵ in these runs. These residuals quantify the tests performed. They do not certify a distance between unrestricted orbits. [Checker](phase_rectangles.py)

We also tested every normalized complex superposition in each of the two raw spans formed by the public graph and one Pandya vector. On the Bloch sphere of a span the mean loss is a quadratic function. Expanding about the graph and bounding its linear and quadratic terms gives a numerical lower estimate of 0.0857142857142857 for each span, equal to 3/35 to floating-point precision. This test fixes the relative site and basis conventions of the supplied files. AME(8,4) remains open. Run `OPENBLAS_NUM_THREADS=1 python3 span_loss.py graph-signs.npy SECOND.npy` with paths to the inputs. [Span calculation](span_loss.py)
