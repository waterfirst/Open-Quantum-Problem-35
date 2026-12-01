# Qubit seeds for 21 and 23 parties

A 10-uniform, rank-256 qubit mixture gives AME(21,514). An 11-uniform, rank-128 qubit mixture gives AME(23,262). Each row below gives an entire family AME(N,2q) for odd prime powers q at or above the stated threshold. The comparison column uses the sufficient bound in Pandya’s Corollary II.2. Historical priority and optimal thresholds are undetermined. [Rank criterion, Theorem II.6](https://arxiv.org/html/2611.17216v2#S2.SS5) · [Integer certificates](seed-families.json)

| Parties | Binary checks | Minimum stabilizer weight | Seed rank | Sufficient q | First admissible q | Cor. II.2 |
|---:|---:|---:|---:|---:|---:|---:|
| 19 | 12 | 10 | 128 | 128 | 131 | 131,072 |
| 21 | 13 | 11 | 256 | 256 | 257 | 524,288 |
| 23 | 16 | 12 | 128 | 128 | 131 | 2,097,152 |

## From a length-30 code to both seeds

Take the known extended quaternary quadratic-residue code of length 30. A binary symplectic representation turns its Hermitian self-orthogonal words into commuting Pauli strings. We give the generator recipe so that neither a code-table download nor a 30-qubit vector is needed. Let Q be the nonzero quadratic residues modulo 29. Put ω at position 0 and at infinity and 1 at the positions in Q. Use all cyclic shifts of the finite positions and their scalar multiples by ω. Encode 1 as X, ω as Z and ω² as Y. Gaussian elimination gives 30 independent commuting generators. [Grassl’s construction and shortening lineage](https://www.codetables.de/BKLC/BKLC.php?q=4&n=21&k=6)

- **23 parties.** Impose identity on seven discarded sites and delete those coordinates. The surviving subgroup has 16 independent generators. All 65,535 nonidentity products have weight at least 12.
- **21 parties.** Impose identity on eight discarded sites and allow I or Z on a ninth site. Delete all nine coordinates. The additional I/Z constraint is what a computational-basis projection permits. The surviving subgroup has 13 independent generators. All 8,191 nonidentity products have weight at least 11.

For either unsigned generator list choose positive Hermitian representatives. Independence and commutation give a nonempty common +1 eigenspace of dimension 2^(N−m) for m checks. Its normalized projector is the signed stabilizer sum divided by 2^N. On any set of at most (N−1)/2 sites every nonidentity term has support outside the set and vanishes under the partial trace. The resulting seed therefore satisfies Theorem II.6. Sign choices leave this weight proof intact. The first admissible fields exceed N in both rows. The extra projection in the 21-site construction retains one more binary check than simply tracing nine sites.

Run `python3 seed_families.py` here and compare its output with [the generator lists and complete histograms](seed-families.json). [Construction code](seed_families.py)

## An unbounded sequence of party counts

Let m ≥ 3, N = 2^m−1 and k = (N−1)/2. Index sites by the nonzero vectors of F₂^m. For each coordinate j take both an X-check and a Z-check supported on the vectors with j-th bit one. Each support has size 2^(m−1) and each pair of distinct supports intersects in 2^(m−2) sites. These numbers are even, so the 2m independent generators commute. A nonidentity product contains the support of a nonzero linear functional, of size 2^(m−1) = k+1. Its projector is k-uniform and has rank 2^(N−2m). Pandya’s criterion yields AME(N,2q) whenever the odd prime power q ≥ max(N, 2^(N−2m)). For N=31 the rank is 2,097,152. The standalone generator certificate checks all 1,024 products in this example. This is a sufficient family for infinitely many N.

## How far one can move inside the 19-site seed

Every logical Pauli on the original 18-site, rank-64 code is a coset of its stabilizer in its Pauli centralizer. Exact enumeration gives the following minimum weights for the 4,095 nonidentity cosets.

| Minimum weight | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|
| Logical cosets | 648 | 1,953 | 1,368 | 126 |

Tensoring any of these representatives with any Pauli on site 19 gives weight at most nine. The three nonidentity Paulis acting only on site 19 also qualify. A nine-uniform density operator has zero expectation for every one of these observables. On the 128-dimensional code support they represent a complete traceless logical Pauli basis. Hence the normalized projector is the **unique** nine-uniform state on that support, even when eigenvectors and eigenvalues vary.

One may instead retain only an index-two subgroup H of the twelve original checks, giving a 256-dimensional support on 19 sites. We checked every one of the 4,095 choices, using 237 orbits of the simultaneous block shift and global multiplication by ω. None permits two new commuting, independent generators that preserve minimum weight ten. For this test each 18-site logical coset used in a two-dimensional extension must have minimum weight at least nine. Anticommuting old representatives can be paired with distinct new-site axes. For commuting representatives the axes commute, so at least one of the three nonzero combinations must already have minimum weight ten. A generator supported only on the added site would violate the weight condition.

For 1,296 of the enlarged supports a stronger arbitrary-spectrum test succeeds. A binary character takes value one on every 18-site coset of minimum weight at least nine. Extend that character trivially on the added qubit. Every nonconstant logical Pauli coefficient allowed by nine-uniformity is odd under this character. Conjugation by its implementing logical Pauli therefore sends ρ−I/256 to its negative. Positivity in both spectra implies λ_max(ρ) ≤ 2/256, hence rank at least 128. The remaining supports have no conclusion from this character test. The unrestricted rank interval remains 19 through 128. [Neighborhood checker, NumPy 2](seed19_neighborhood.py) · [Counts](seed19-neighborhood.json) · [Earlier LP proof](REPORT.md)

## Ideal circuits and an interactive calculation

For each odd-party seed, complete the m generators to a Clifford encoder, initialize the remaining N−m input qubits as halves of Bell pairs, and apply the encoder on the N data qubits. Ignoring the reference halves produces the normalized projector. The circuit checker evolves the ideal Clifford tableau, verifies each signed generator expectation is +1, and checks the rank of the stabilizer subgroup on the data. This uses 26, 29 and 30 total qubits, respectively. Hardware noise, device connectivity and experimental tomography are outside this simulation. The full AME would use at least 171, 210 and 207 data qubits, respectively, with independent binary registers for the local levels, before workspace. [Circuit builder, Stim 1.15](seed_circuits.py) · [19-site QASM](seed19.qasm) · [21-site QASM](seed21.qasm) · [23-site QASM](seed23.qasm)

The browser calculates the seed marginal on a selected set A by counting the stabilizers supported entirely there. If that count is C, its spectrum has rank 2^|A|/C with equal nonzero eigenvalues. The full AME mode evaluates the spectrum guaranteed by the construction. [Open the simulator](https://waterfirst.github.io/Open-Quantum-Problem-35/simulator/?lang=en)
