# Independent audit of Gemini's OA(1024,8,4,4) construction

The supplied 3x8 GF4 matrix has 64 distinct row-space codewords and minimum nonzero Hamming weight exactly 5. Its kernel has exactly 1024 words. Exhaustive checking confirms that every one of the 70 four-coordinate projections contains each possible four-symbol word exactly four times. This verifies the proposed orthogonal array.

It does not yet supply AME amplitudes. With all coefficients +1/32, every balanced flattening splits (after row/column permutations) into 64 complete 4x4 blocks. Its Schmidt rank is 64 and marginal purity is 1/64, so normalized mean-purity loss is 3, not zero.

## The remaining small-block phase problem
Assign coefficient exp(i theta_c)/32 to each of the 1024 codewords. For any cut, the flattening retains 64 disjoint 4x4 blocks Z/32, with each entry of Z of modulus one. The cut is maximally entangled iff every block satisfies Z Z^dagger = 4 I_4: indeed (Z/32)(Z/32)^dagger=I_4/256.

Thus the phase-only ansatz is AME iff all 35*64=2240 blocks are complex Hadamard matrices simultaneously. A single block can be made Hadamard, but all blocks share the same 1024 phase variables across cuts; independently assigning phases to each block is invalid. Fixing one overall phase leaves 1023 phase parameters. This is a sufficient construction ansatz, not a complete parameterization of every AME(8,4).

All block-to-codeword index maps are saved in result.json for a subsequent optimizer or exact constraint solver. support.npy stores the 1024 words. check.py independently reproduces every check with integer arithmetic.

## Claims not established by the supplied argument
- A Griesmer lower bound being satisfied alone would not establish code existence; the explicit matrix and enumeration do establish this particular code.
- Excluding support size 256 does not imply arbitrary AME supports have size >=512: the multiple-of-256 argument requires uniform amplitude magnitudes (an ordinary OA ansatz). General unequal nonzero magnitudes need separate treatment.
- A length upper bound of 7 does not prove existence at length 7, or force the specific 34/35, rank-2 failure of an unrelated full-support graph candidate.
- Our original graph states have all 65536 amplitudes nonzero; they are not support-256 OA states.
- Matching 16^4 and 4^8 as integers does not identify the tensor-factor structure of an 8-party local-dimension-16 code with an 8-party local-dimension-4 state.

No AME candidate or impossibility proof has been obtained here. No novelty or complete literature audit claimed. AI-assisted independent verification.
