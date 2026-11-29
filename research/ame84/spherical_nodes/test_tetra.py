"""Exact swap-moment obstruction, all-cut graph verification, and chiral phase scan."""
from pathlib import Path
from itertools import combinations,permutations,product
from math import comb
from fractions import Fraction
import json,sys
import numpy as np
import sympy as sp
from scipy.optimize import minimize

OUT=Path(__file__).resolve().parent
sys.path.insert(0,str(OUT.parents[0]/'four_copy_and_phases'))
from hadamard_phases import load_support
CUTS=[(0,)+p for p in combinations(range(1,8),3)]
BAD=(0,1,3,6)
def extract(t,c):
    return t.transpose(c+tuple(i for i in range(8) if i not in c)).reshape(256,256)
def verify_dense(t):
    norm=int(np.sum(t*t))
    scores=[]
    for c in CUTS:
        m=extract(t,c)
        g=m@m.T
        scores.append(256*Fraction(int(np.sum(g*g)),norm**2)-1)
    return scores
def graph_witness():
    g=json.loads((OUT/'graphs.json').read_text())
    rows=g['witness_rows']
    digits=np.indices((4,)*8,dtype=np.int8)
    expo=np.zeros((4,)*8,dtype=np.int8)
    for i,j in combinations(range(8),2):
        if rows[i]>>j&1:expo^=(digits[i]==digits[j])
    tensor=(1-2*expo).astype(np.int64)
    orig=verify_dense(tensor)
    good=next(c for c,v in zip(CUTS,orig) if v==0)
    perm=[0]*8
    for a,b in zip(BAD+tuple(i for i in range(8) if i not in BAD),
                   good+tuple(i for i in range(8) if i not in good)):
        perm[a]=b
    values=verify_dense(tensor.transpose(perm))
    assert values[CUTS.index(BAD)]==0 and sum(values)==g['minimum_numerator']
    return dict(permutation=perm,loss=str(sum(values)/35),perfect_cuts=values.count(0),
                cut_penalties={''.join(str(i+1) for i in c):str(v) for c,v in zip(CUTS,values)})
def parity():
    even=list(range(0,9,2))
    mat=sp.Matrix([[comb(k,j) for k in even] for j in range(5)])
    rhs=sp.Matrix([sp.Rational(comb(8,j),4**j) for j in range(5)])
    p=mat.inv()*rhs
    k=sp.symbols('k')
    f=k*(k-2)*(k-4)*(k-6)/384
    diffs=[sp.expand(sum((-1)**(j-i)*comb(j,i)*f.subs(k,i) for i in range(j+1))) for j in range(5)]
    assert (sp.Matrix(diffs).T*rhs)[0]==p[-1]==-sp.Rational(13,2048)
    assert 8*(sp.Rational(1,64)-sp.Rational(1,256))*diffs[4] < -p[-1]
    return dict(formal_probabilities={str(k):str(x) for k,x in zip(even,p)},
                binomial_polynomial=[str(x) for x in diffs],upper_bound_exact_cuts=30)
def triple_features(words):
    v=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])
    assert np.array_equal(v@v.T,4*np.eye(4)-1)
    det=np.einsum('ijk,lk->ijl',np.cross(v[:,None,:],v[None,:,:]),v)
    assert np.all(det%4==0)
    triples=list(combinations(range(8),3))
    return triples,np.array([det[words[:,a],words[:,b],words[:,c]]//4 for a,b,c in triples],dtype=np.int8)
def rectangles(blocks,signs):
    i,j=np.triu_indices(4,k=1)
    a,b=blocks[:,:,i,:][:,:,:,i],blocks[:,:,j,:][:,:,:,i]
    c,d=blocks[:,:,i,:][:,:,:,j],blocks[:,:,j,:][:,:,:,j]
    idx=np.stack((a,b,c,d)).reshape(4,35,-1)
    coeff=np.prod(signs[idx],axis=0)
    return idx,coeff
def strict_positive(poly,y):
    if poly.is_zero or poly.eval(-1)<=0 or poly.eval(1)<=0: return False
    return poly.count_roots(-1,1)==0
def nonnegative(poly,y):
    if poly.is_zero: return True
    # Strip endpoint factors, and inspect odd multiplicity interior zeros.
    while poly.eval(1)==0: poly=poly.exquo(sp.Poly(1-y,y))
    while poly.eval(-1)==0: poly=poly.exquo(sp.Poly(1+y,y))
    if poly.eval(-1)<0 or poly.eval(1)<0:return False
    return all(m%2==0 or part.count_roots(-1,1)==0 for part,m in poly.sqf_list()[1])
def chirality():
    words,signs,cuts,blocks=load_support()
    assert cuts==CUTS
    triples,features=triple_features(words)
    idx,coeff=rectangles(blocks,signs)
    bad=cuts.index(BAD)
    y=sp.symbols('y')
    T=np.array([sp.chebyshevt(k,y) for k in range(5)],dtype=object)
    # For each unordered pair of block rows the off-diagonal norm has 4 diagonal
    # terms and 6 conjugate pairs. Sum both orders of the row pair.
    passed=0; immutable=0; records=[]; repairs=[]
    for triple,zh in zip(triples,features):
        diff=np.abs(zh[idx[0]]-zh[idx[1]]-zh[idx[2]]+zh[idx[3]])
        counts=np.array([np.sum(coeff*(diff==k),axis=1) for k in range(5)]).T
        # 4096 times the cut penalty, with nonnegative squared row norms.
        polys=4*(counts@T)+2*4*64*6
        total=sp.Poly(sum(polys)-3*4096,y,domain=sp.QQ)
        badpoly=sp.Poly(polys[bad],y,domain=sp.QQ)
        passed+=int(nonnegative(total,y))
        immutable+=int(strict_positive(badpoly,y))
        for root in set(sp.real_roots(badpoly)):
            if -1<=root<=1:
                repairs.append((total.eval(root)/4096+3,triple,root))
        records.append([list(np.array(triple)+1),list(map(int,total.all_coeffs())),list(map(int,badpoly.all_coeffs()))])
        assert total.eval(1)==0 and badpoly.eval(1)==3*4096
    # Numeric joint searches; all cuts are weighted equally.
    rng=np.random.default_rng(840311)
    H=features.astype(float)
    def evaluate(params):
        state=signs*np.exp(1j*(params@H))
        mat=state[blocks]
        residual=mat@mat.conj().swapaxes(-1,-2)-4*np.eye(4)
        costs=(residual.real**2+residual.imag**2).sum(axis=(1,2,3))/4096
        grad_z=4*(mat.conj()*(residual@mat)).imag/(35*4096)
        grad=np.bincount(blocks.ravel(),weights=grad_z.ravel(),minlength=1024)
        return float(costs.mean()),H@grad,costs
    def fun(p): return evaluate(p)[:2]
    sample=rng.normal(size=56); direction=rng.normal(size=56)
    diff=(fun(sample+1e-6*direction)[0]-fun(sample-1e-6*direction)[0])/2e-6
    assert abs(diff-fun(sample)[1]@direction)<1e-7
    trials=[]
    for width in (.12,.3,.65,1.15,1.8,3):
        start=rng.normal(0,width,56)
        base=fun(start)[0]
        opt=minimize(fun,start,method='L-BFGS-B',jac=True,options={'maxiter':220,'ftol':2e-13,'gtol':1e-8})
        loss,_,costs=evaluate(opt.x)
        trials.append(dict(width=width,initial=base,loss=loss,target_penalty=float(costs[bad]),iterations=int(opt.nit)))
    assert all(root==-1 for _,_,root in repairs)
    pen,triple,_=min(repairs)
    a=features[triples.index(triple)]
    dense=np.zeros((4,)*8,dtype=np.int64)
    dense[tuple(words.T)]=signs*np.where(a==0,1,-1)
    exact=verify_dense(dense)
    assert exact[bad]==0 and Fraction(pen)==sum(exact)
    return dict(best_exact_repair=dict(triple=[i+1 for i in triple],cos_angle=-1,
                perfect_cuts=exact.count(0),loss=str(sum(exact)/35),
                scores={''.join(str(i+1) for i in c):str(u) for c,u in zip(CUTS,exact)}),
                repairable_triples=len(repairs), triples=len(triples),single_angle_lower_bound_passes=passed,
                single_angle_target_strictly_positive=immutable,seed=840311,joint_numerical_trials=trials,
                single_angle_polynomials=records)
if __name__=='__main__':
    print(json.dumps(dict(parity=parity(),graph=graph_witness(),chiral=chirality()),default=int,indent=2))
