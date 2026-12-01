# Where the defect goes between the graph and Dirac endpoints

The public graph and the tied Dirac construction each pass 34 of 35 balanced cuts. Along the controlled-phase path between their local-unitary classes, the mean loss is exactly

$$ L(\theta)=\frac{3+15\sin^2\theta}{35}. $$

At the midpoint, 90°, both exceptional endpoint cuts have loss 3/4. Another 22 cuts have loss 3/4 each. The remaining 11 have zero loss throughout. Thus the sum reaches 18 at the midpoint, compared with 3 at either endpoint. This describes one explicit path; the unrestricted minimum for AME(8,4) remains open. [Play the path](https://waterfirst.github.io/Open-Quantum-Problem-35/simulator/?n=8&lang=en&play=1) · [Integer checker](phase_spectrum.py)

## State and normalization

Index the 65,536 amplitudes by a 16-bit word x. Let G(x) be the published graph sign. Write u and v for the binary dot products of x with 31517 and 40251, taken modulo two. The displayed state has amplitudes G(x) exp(iθuv)/256. All amplitudes retain their original modulus. At π the state agrees with the tied Dirac construction up to the product of single-qubit Z phases specified by its common shift. Those phases preserve the spectrum across every party cut. [Endpoint formula](tie.py)

For a balanced cut the displayed loss is 256 Tr(ρ²)−1. Each cut is counted once, identifying it with its complement. Write c = cos²(θ/2) and s = sin²(θ/2).

| Balanced cuts | Count | Loss per cut |
|---|---:|---:|
| 1247 versus 3568 | 1 | 3c² |
| 1456 versus 2378 | 1 | 3s² |
| Cuts acquiring loss in the interior | 22 | (3/4) sin² θ |
| Cuts flat along the whole path | 11 | 0 |

## Certifying the spectrum at every angle

For any subset work on the smaller side, of dimension D. Zeros pad the spectrum on the larger side. Reshape the signs into disjoint integer matrices A and B for uv=0 and uv=1. The cut coefficient matrix is (A+zB)/256, where z=exp(iθ). Set W=Dρ−I. Each matrix entry of W is a Laurent polynomial in z of degree at most one in either direction.

For flat cuts the checker verifies that all coefficients of W vanish. On the two endpoint-defect types it checks W²−2tW−3t²I=0, using t=c for the original defect and t=s for the final defect. The scaled eigenvalues of Dρ are 1−t and 1+3t, with multiplicities 3D/4 and D/4 whenever they differ. For the interior-loss type it checks W²=(3/4)sin²θ I. The scaled eigenvalues are 1±(√3/2)sin θ with equal multiplicity. In both cases the trace fixes the multiplicities when the roots are distinct. At a repeated root Hermiticity gives W=0. These identities also determine the entropy, purity and rank for unbalanced subsets. In particular, full rank at an intermediate angle can coexist with unequal eigenvalues.

After multiplying by z², every tested quadratic identity has polynomial degree at most four. Five distinct unit-circle inputs therefore certify the complete path. We use z=1, −1, i, −i and (3+4i)/5, checking the real and imaginary parts with integer arithmetic. The largest non-flat matrices have 256 rows, and all intermediate integer products fit in the signed 64-bit representation. The checker covers all 256 labeled subsets with complement symmetry. To regenerate the browser's classification and QASM gate lists, run `OPENBLAS_NUM_THREADS=1 python3 simulator/export_data.py` at the repository root.
