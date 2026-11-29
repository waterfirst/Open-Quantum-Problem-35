# AME(8,4) progress note for OpenQuantumProblem35.oqp_35

Our search reduced its own best normalized mean purity loss from **8/35 to 3/35**, a relative decrease of 62.5%. Here the loss is the mean of 256 Tr(ρ_A²) − 1 over the 35 complementary four-versus-four cuts. The previous paired-qubit graph passed 27 cuts. An explicit quadratic-sign state on a 1,024-word orthogonal array passes **34 cuts exactly**. On the remaining cut {1,2,4,7} ∣ {3,5,6,8}, the reduced state has 64 eigenvalues equal to 1/64 and 192 zeros. Integer Gram matrices verify all cuts independently for both the sparse and the locally equivalent full-support graph representation.

For this particular OA, the binary quadratic-sign family attains its minimum at 3/35. At the candidate the projective Hessian has 130,950 positive directions and 120 zero directions corresponding precisely to local unitaries. Applying the joint phase i^(x₂x₃) on the sparse support repairs the exceptional cut but raises total loss to 19/70. Of 382 disjoint 2,048-word shifted unions in a 500-shift sample, 319 have a one-entry overlap between two rows or columns in at least one cut. This rules out an AME state having exactly each such union as its support. Whether any pure state can attain zero loss remains open in this investigation.

한국어 · 이전 후보에서 8/35였던 손실을 3/35로 낮췄다. 새 후보는 35개 분할 중 34개에서 최대 얽힘을 정확히 만족하고, 나머지 분할의 슈미트 랭크는 64다. 국소 최솟값과 일부 위상·지지집합의 배제 조건을 확인했다. AME(8,4)의 존재 여부와 전체 OQP 35의 분류는 이 결과로 결정되지 않는다.

Run `python3 verify_candidate.py` at the repository root. [README and reproducible artifacts](README.md)
