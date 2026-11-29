"""Rational vertices of a two-logical-qubit purity relaxation, and a four-mode repair."""
from fractions import Fraction
from itertools import combinations,product
from math import comb,lcm
import json
import numpy as np
from sympy import Matrix
from modes import geometry,weights,load_support

def symplectic(p,q):
    return ((p//4 & q%4)^(q//4 & p%4)).bit_count()%2

def solve(cols,rhs):
    """Solve a 6x6 integral system by fraction-free forward elimination."""
    n=len(rhs)
    a=[row+[v] for row,v in zip(cols,rhs)]
    divisor=1
    for k in range(n-1):
        p=next((i for i in range(k,n) if a[i][k]),None)
        if p is None: return None
        a[k],a[p]=a[p],a[k]
        pivot=a[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n+1):
                num=pivot*a[i][j]-a[i][k]*a[k][j]
                assert num%divisor==0
                a[i][j]=num//divisor
            a[i][k]=0
        divisor=pivot
    if a[-1][-2]==0: return None
    v=[Fraction()]*n
    for i in reversed(range(n)):
        v[i]=(Fraction(a[i][-1])-sum(a[i][j]*v[j] for j in range(i+1,n)))/a[i][i]
    return v

def vertices():
    # r_P=|<v|P|v>|² obeys 4r_P=sum_Q (-1)^[P,Q] r_Q for pure two-qubit v.
    constraints=[[(-1)**symplectic(i,j)-4*int(i==j) for j in range(16)] for i in range(16)]
    indep=Matrix([r[1:] for r in constraints]).T.rref()[1]
    eq=[constraints[i] for i in indep]
    assert len(eq)==6
    poly=set()
    for indices in combinations(range(1,16),len(eq)):
        x=solve([[r[i] for i in indices] for r in eq],[-r[0] for r in eq])
        if x is None or min(x)<0: continue
        r=[Fraction()]*16
        r[0]=Fraction(1)
        for i,t in zip(indices,x): r[i]=t
        assert all(sum(c*t for c,t in zip(row,r))==0 for row in constraints)
        poly.add(tuple(r))
    return sorted(poly)

def run():
    U,V,target,par=geometry()
    pairs,W=weights(U,V,target,par)
    flat=W.reshape(-1,16).astype(np.int64)
    poly=vertices()
    denom=lcm(*(v.denominator for r in poly for v in r))
    ve=np.array([[int(v*denom) for v in r] for r in poly],dtype=np.int64)
    lower=(flat@ve.T).min(axis=1)-35*denom
    assert np.all(lower==3*denom)
    words,s,c,blocks=load_support()
    bad=c.index((0,1,3,6))
    p,q=pairs.T
    def full(kernels):
        a,b=kernels[bad,1:3]
        return (par[a&p]*par[b&q]^par[a&q]*par[b&p])==1
    repairs=full(U)&full(V)
    phase_cost=sum(flat[:,4*a+2*(a%2)+a//2] for a in range(4))-35
    best=int(phase_cost[repairs].min())
    j=int(np.flatnonzero(repairs&(phase_cost==best))[0])
    x=np.arange(1024)
    p0,q0=map(int,pairs[j])
    z=s*(1-2*(par[x&p0]&par[x&q0]).astype(int))
    t=z[blocks]; gram=t@t.swapaxes(-1,-2)
    sums=(gram*gram).sum(axis=(1,2,3))
    assert np.all(sums%4096==0)
    scores=sums//4096-1
    assert scores[bad]==0 and int(scores.sum())==best
    # Direct all-cut cross-checks independently of the coefficient derivation.
    dense=np.zeros((4,)*8,dtype=int); dense[tuple(words.T)]=z
    for cut,score in zip(c,scores):
        m=dense.transpose(cut+tuple(i for i in range(8) if i not in cut)).reshape(256,256)
        rho=m@m.T
        assert np.sum(rho*rho)==4096*(score+1)
    cross=0
    for j in (0,3,45,291,2003,171234):
        lp,lq=pairs[j]; layers=par[x&lp]+2*par[x&lq]
        for amp in (np.array([1,2+3j,1j,-1+1j]), np.array([0,1j,-2,3j])):
            zz=s*amp[layers]; m=zz[blocks]; g=m@m.conj().swapaxes(-1,-2)
            n2=int(np.vdot(amp,amp).real)
            obs=[]
            for a,k in product(range(4),repeat=2):
                total=np.sum(amp.conj()*amp[np.arange(4)^a]*(1-2*par[np.arange(4)&k].astype(int)))
                obs.append(int(total.real)**2+int(total.imag)**2)
            lhs=Fraction(256*int(np.sum(g.real**2+g.imag**2)),int(np.vdot(zz,zz).real)**2)
            assert lhs==Fraction(int(flat[j]@obs),n2*n2)
            cross+=1
    return dict(planes=len(pairs),vert_bases=comb(15,6),vertex_count=len(poly),
                common_denominator=denom,
                all_complex_coefficients_minimum_loss="3/35",
                integer_complex_crosschecks=cross,exact_quadratic_repairs=int(sum(repairs)),
                minimum_loss_within_tested_equal_four_mode_repair=str(Fraction(best,35)),
                example=dict(p=p0,q=q0,original_cut=[1,2,4,7],perfect_cuts=int((scores==0).sum()),
                             penalties={''.join(str(k+1) for k in cut):int(v) for cut,v in zip(c,scores) if v}))
if __name__=='__main__':
    print(json.dumps(run(),indent=2))
