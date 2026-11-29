"""Exact box-dual certificates for the 16-label supports left by the elementary bound."""
from collections import Counter
from fractions import Fraction
import json
from math import lcm

import numpy as np
from scipy.optimize import linprog
from check import coefficients, complement_errors
from witness import HERE
from frames import PARITY, original


def matrices():
    p=np.arange(256)
    anti=PARITY[((p>>4)[:,None]&(p%16))^((p%16)[:,None]&(p>>4))]
    # 4*s_P <= sum_Q (-1)^[P,Q] s_Q for rank(rho)<=4, dimension 16.
    full=4*np.eye(256,dtype=int)-(1-2*anti)
    return full[:,1:],-full[:,0],anti


def certify(cost, a, b, constant):
    sol=linprog(cost,A_ub=a,b_ub=b,bounds=(0,1),method="highs")
    assert sol.success
    lambdas=[Fraction(max(0.,-x)).limit_denominator(10000) for x in sol.ineqlin.marginals]
    den=lcm(*(v.denominator for v in lambdas))
    # Floating duals guide the choice. Only this integer inequality is used as a certificate.
    nonzero=[(j,int(v*den)) for j,v in enumerate(lambdas) if v]
    reduced=[den*int(c) for c in cost]
    scalar=den*constant
    for j,v in nonzero:
        scalar-=int(b[j])*v
        reduced=[r+int(aij)*v for r,aij in zip(reduced,a[j])]
    lower=Fraction(scalar+sum(min(0,r) for r in reduced),den)
    return lower,dict(denominator=den,multipliers=nonzero)


def run():
    prior=json.loads((HERE/'extensions.json').read_text())
    rows,c,_=original()
    err=complement_errors(rows)
    a,b,anti=matrices()
    hist=Counter(); certs={};unresolved=[]
    for t,_,_ in prior['optimization_35L']:
        _,n=coefficients(err,[c[1],c[2],1466,t])
        n=n.ravel()
        cheap=np.flatnonzero(n[1:]<=2)+1
        more=[]; pair_names=[]
        for k,i in enumerate(cheap):
            for j in cheap[:k]:
                # A commuting pair of Pauli expectations satisfies
                # s_i+s_j <= 1+s_(ixorj); an anticommuting pair satisfies <=1.
                row=np.zeros(255,int)
                row[i-1]=row[j-1]=1
                if not anti[i,j]:
                    row[(i^j)-1]=-1
                more.append(row);pair_names.append((int(i),int(j)))
        aa=np.vstack([a,*more])
        bb=np.r_[b,np.ones(len(more),int)]
        lower,cert=certify(n[1:],aa,bb,int(n[0]))
        assert lower<=3
        hist[str(lower)]+=1
        if lower==3:
            # Specify additional rows by their Pauli pair, not their position.
            cert['multipliers']=[(i if i<256 else pair_names[i-256],v) for i,v in cert['multipliers']]
            certs[str(t)]=cert
        else:
            unresolved.append(dict(extra_label=t,lower_bound_35L=str(lower)))
    return dict(basic_solved=1044,additional_solved=len(certs),unresolved=len(unresolved),
                bound_histogram=hist,unresolved_supports=unresolved,certificates=certs)


if __name__=='__main__':
    print(json.dumps(run(),separators=(',',':')))
