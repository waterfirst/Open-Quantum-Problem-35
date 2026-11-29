"""Exact necessary AME constraints; feasibility is NOT state existence.
Source: https://arxiv.org/html/1708.06298v2 Eq.(1), MacWilliams identity.
No external dependencies. All arithmetic uses rational numbers.
"""
from fractions import Fraction as F
from math import comb
import json
from pathlib import Path

def c(n,k):
    return comb(n,k) if 0 <= k <= n else 0

def check(n,q):
    purity=[F(1,q**min(k,n-k)) for k in range(n+1)]
    A=[]
    for k in range(n+1):
        A.append(q**k*c(n,k)*purity[k]-sum(c(n-j,k-j)*A[j] for j in range(k)))
    # For rank-one projector A=B, B_j=q^-n sum_i K_j(i;q^2) A_i.
    transformed=[]
    for j in range(n+1):
        transformed.append(sum(A[i]*sum((-1)**s*(q*q-1)**(j-s)*c(i,s)*c(n-i,j-s)
                           for s in range(j+1)) for i in range(n+1))/q**n)
    # Each fixed T has |T|=t: sum_S (-1)^|S intersect T| purity(S).
    shadow=[sum((-1)**a*c(t,a)*c(n-t,b)*purity[a+b]
                for a in range(t+1) for b in range(n-t+1)) for t in range(n+1)]
    # Independently enumerate all S,T for these small control sizes.
    for T in range(1<<n):
        brute=sum((-1)**((S&T).bit_count())*purity[S.bit_count()] for S in range(1<<n))
        assert brute==shadow[T.bit_count()]
    assert A==transformed
    assert sum(A)==q**n
    assert all(A[k]==0 for k in range(1,n//2+1))
    return dict(n=n,q=q,A=list(map(str,A)),shadow_per_fixed_T_size=list(map(str,shadow)),
                macwilliams_exact=True,nonnegative_A=all(x>=0 for x in A),
                nonnegative_shadow=all(x>=0 for x in shadow),
                conclusion='necessary constraints feasible; existence undecided' if min(A+shadow)>=0 else 'necessary constraint violated')

results=[check(n,q) for n,q in [(8,4),(4,2),(4,3),(6,2),(8,3)]]
assert results[0]['nonnegative_A'] and results[0]['nonnegative_shadow']
assert not results[1]['nonnegative_shadow']
assert results[2]['nonnegative_shadow'] and results[3]['nonnegative_shadow']
assert not results[4]['nonnegative_shadow']
out={'method':'Exact elimination of fixed AME purity constraints; no floating-point LP solver needed',
     'scope':'Shor-Laflamme positivity, rank-one MacWilliams, all subset shadow inequalities for M=N=rho only',
     'results':results}
Path(__file__).with_name('result.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
