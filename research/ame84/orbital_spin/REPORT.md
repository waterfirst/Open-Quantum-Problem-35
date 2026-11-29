# Orbital phases and electron spin in AME(8,4)

Use eight distinguishable sites occupied by one electron each. Each site has two orthogonal spatial modes and two spin projections. Products of creation operators in increasing site order embed every eight-ququart state isometrically in fermionic Fock space. Regrouping sites across a cut introduces a common sign, since the occupation at each site is fixed. Thus the usual four-site marginals apply to this encoding.

## A restriction from total spin

Take units with $\hbar=1$. For spin operators on the eight sites let $C=(\sum_i\mathbf s_i)^2$. The operators $C$ and $C^2$ are sums of terms supported on at most two and four sites respectively. An AME therefore gives these observables the infinite-temperature spin-trace values $\operatorname{Tr}(C)/256=6$ and $\operatorname{Tr}(C^2)/256=57$. This is a statement about reduced states in a **pure** state. The variance is 21, which excludes every eigenstate of $C$, including $S=2$.

For an arbitrary pure state of the sites with fixed total spin $S$, trace out all orbitals. For each four-site subsystem, the Hilbert–Schmidt norm bound for tracing out its 16-dimensional orbital factor gives $256\operatorname{Tr}\rho_A^2\ge16\operatorname{Tr}\rho_{A,\mathrm{spin}}^2$. Average over all 70 subsets of size four. This gives the same full-site mean as the 35 cuts because full-site complementary purities agree. This equality of complementary purities need not hold for the spin-only state.

Average the spin state over site permutations and simultaneous spin rotations. Convexity of the squared Hilbert–Schmidt norm ensures that the four-spin purity of the average is at most the mean four-spin purity before averaging. The two commuting group actions on a fixed-spin sector jointly act irreducibly by Schur–Weyl duality. The average state is therefore the total-spin projector divided by its rank. [Schur and Clebsch–Gordan transforms](https://arxiv.org/abs/quant-ph/0407082)

Four spins on each side have spins $j=0,1,2$ with multiplicities $m_j=2,3,1$. Coupling $j$ to its complement's spin $k$ produces one copy of $S$ precisely when $|j-k|\le S\le j+k$. After averaging, the probability of $j$ is proportional to $m_j\sum_k m_k\mathbf 1_{|j-k|\le S\le j+k}$. Within that block the four-spin marginal is uniform on $m_j(2j+1)$ dimensions. With normalized probabilities $p_j$ this yields

$$
L\;\ge\;16\sum_{j=0}^2\frac{p_j^2}{m_j(2j+1)}-1.
$$

| Total spin | Four-spin probabilities for $j=0,1,2$ | Lower bound on $L$ |
|---:|---|---:|
| 0 | 2/7, 9/14, 1/14 | 99/245 |
| 1 | 3/14, 9/14, 1/7 | 41/245 |
| 2 | 1/10, 3/5, 3/10 | 1/125 |
| 3 | 0, 3/7, 4/7 | 13/35 |
| 4 | 0, 0, 1 | 11/5 |

Attainment by a pure orbital–spin state is open in this calculation. An independent integer check builds the 256-dimensional operator $C=-8I+\sum_{i<j}\mathrm{SWAP}_{ij}$, forms its five spectral projectors by polynomial interpolation, and directly traces out four spins. [Integer check](spin_bounds.py) · [Exact output](spin-bounds.json)

## A constructive phase test

Place the eight sites at cube vertices in lexicographic order. Select an orbital pair $(s,e)$ with $e=p$ or $d$ along a common Cartesian axis. A local label is $2o+b$, where $o$ is the orbital index and the spin sign is $(-1)^b$. For a bond with direction cosine $c$, use angular intensities $h_s=1$, $h_p=c^2$ and $h_d=((3c^2-1)/2)^2$. These model the squared angular factors of the real $m=0$ orbitals. They omit radial dependence. [NIST DLMF, spherical harmonics](https://dlmf.nist.gov/14.30)

Start with the sparse OA1024 signed state. In each of the three orbital occupation channels $(s,s),(s,e),(e,e)$, sum the products of angular intensities and the two spin signs over matching bonds. Exponentiating a separately weighted sum of the three channels changes the joint phases. This is a chosen intersite interaction model. It imposes no fixed-total-spin condition.

For each of two orbital pairs and three axes, scale each channel to primitive integer values and test all 64 combinations of quarter turns. Integer block Gram matrices give a minimum of **3/35**, including the original state among the 384 settings. Four additional continuous optimization runs per family started at finite random angles. Each final loss was recomputed independently from all 35 dense cut matrices. Across these 24 runs there was no improvement beyond numerical precision. The continuous and unrestricted minima remain unknown. [Experiment](orbital_phases.py) · [All starts and results](orbital-phases.json)

Run from the project root with Python, NumPy and SciPy.

```sh
python3 research/ame84/orbital_spin/spin_bounds.py
OPENBLAS_NUM_THREADS=1 python3 research/ame84/orbital_spin/orbital_phases.py
```
