# Dissecting the 34/35 candidate

Scope: one specified GF4 graph candidate and one two-edge repair. No general existence/nonexistence conclusion, no novelty claim.

1. The failing cut is A={1,5,6,7}, B={2,3,4,8}. Its GF4 cross-adjacency has rank 2, so the Schmidt rank is 4^2=16, not the required 256. The reduced state has 16 eigenvalues 1/16 and 240 zeros. Purity is 1/16. Loss=256*mean(purity)-1=15/35=3/7. Thus passing 34 cuts does not mean a small remaining error.

2. Exact enumeration: all 84 one-edge changes fail to fix this cut. This also follows from rank(A+Delta)<=rank(A)+1 for a single changed crossing entry. Among all 3402 two-edge changes, 450 repair the old bad cut, but each breaks at least one formerly good cut. This exhausts only this radius-two neighborhood.

3. A concrete repair changes edge (1,2) from 2 to 3 and edge (3,7) from 3 to 2 in the encoding GF4={0,1,a,a+1}. It repairs the original cut while breaking A={1,3,4,6}, B={2,5,7,8}, again to cross-rank 2. All other 34 cuts pass. Failure moves rather than vanishes.

4. Let s be the original normalized state and t this repair. Their overlap is exactly 1/16. All complex superpositions with a nonzero s coefficient can be written (s+(u+i v)t)/sqrt(N), real u,v, where N=1+u^2+v^2+u/8=(u+1/16)^2+v^2+255/256>0. Exact integer partial-trace contractions give the loss identity

L(u,v) = 3/7 + 3*(549*u^2+296*v^2)/(1120*N^2).

The t-only endpoint has loss 3/7 as well. Therefore NO state in this two-dimensional complex span improves on the endpoints, and none is AME. This is an exact algebraic calculation from integer Gram matrices (saved in span-result.json), not merely an optimizer failure. It is not formalized against the Lean state definition. Numerical optimization independently returns 0.4285714285714284; SVD validation gives 0.42857142857146924.

A useful next subproblem is whether a third independently chosen repair introduces cross terms that permit descent, or whether deformations outside the graph-state family can preserve the 34 good marginals while repairing the remaining one. Neither is settled by the two-state calculation. Avoid extrapolating this limited-span obstruction to all non-stabilizer states.

Reproduce analyze.py then span.py. All computations CPU, no target proof submitted. AI-assisted investigation.
