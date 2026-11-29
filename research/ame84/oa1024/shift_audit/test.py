"""Audit the OA and optimize equal-modulus amplitudes on two translated supports."""
import json
import sys
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.optimize import minimize


root = Path(sys.argv[1])
out = Path(sys.argv[2])
candidate_dir = root / 'phase_recombination'
words = np.load(root / 'support.npy')
weights = np.array([64,16,4,1])
full_weights = 4**np.arange(7,-1,-1)
words = words[np.argsort(words[:,:5] @ full_weights[-5:])]
signs = np.load(candidate_dir / 'quadratic-signs.npy')
graph = np.load(candidate_dir / 'graph-signs.npy').reshape((4,)*8)
bad = (0,1,3,6)
cuts = [cut for cut in combinations(range(8),4) if 0 in cut]
def sides(coords,cut):
    b = tuple(i for i in range(8) if i not in cut)
    return coords[:,cut] @ weights, coords[:,b] @ weights
def direct(coords,values):
    data = []
    for cut in cuts:
        m=np.zeros((256,256),dtype=complex)
        m[sides(coords,cut)]=values
        rho=m@m.conj().T
        data.append(float(np.vdot(rho-np.eye(256)/256,rho-np.eye(256)/256).real*256))
    return data

a,b=sides(words,bad)
sparse_matrix=np.zeros((256,256),int)
sparse_matrix[a,b]=signs
assert np.array_equal(np.bincount(a),np.full(256,4)) and np.array_equal(np.bincount(b),np.full(256,4))
assert np.linalg.matrix_rank(sparse_matrix)==64
# Coordinate phases i^(x2*x3) tested in the previous round.
exponents=words[:,1]*words[:,2]
qre=np.array([1,0,-1,0])[exponents%4]*signs
qim=np.array([0,1,0,-1])[exponents%4]*signs
qr=np.zeros_like(sparse_matrix); qi=np.zeros_like(qr)
qr[a,b]=qre;qi[a,b]=qim
assert np.array_equal(qr@qr.T+qi@qi.T,4*np.eye(256,dtype=int))
assert np.array_equal(qi@qr.T,qr@qi.T)
graphcoords=np.argwhere(graph!=0)
ga,gb=sides(graphcoords,bad)
info=dict(graph_nonzero=len(graphcoords),graph_projected_row_counts=sorted(set(np.bincount(ga).tolist())),
    graph_projected_col_counts=sorted(set(np.bincount(gb).tolist())),oa_nonzero=len(words),
    oa_rows=len(set(a)),oa_cols=len(set(b)),oa_rank_before=64,oa_rank_after_quarter_wave=256)
shifts=np.random.default_rng(42).integers(0,4,(500,8))
codes=words@full_weights
intersections=[np.intersect1d(codes,((words+s)%4)@full_weights).size for s in shifts]
info['sampled_union_sizes']=dict(Counter(2048-k for k in intersections))
assert all(np.all(np.bincount(sides(words,cut)[0])==4) for cut in combinations(range(8),4))
info['all_500_pass_projection']=True # original support is included in every union
(out/'diagnosis.json').write_text(json.dumps(info,indent=2))
print(info,flush=True)

def objective(coords):
    # For every pair of rows in a cut, group all common columns; evaluate
    # their phase sum. The balanced diagonals already equal 1/256.
    terms=[]; l_indices=[]; r_indices=[]; const=0; max_groups=0
    for cut in cuts:
        row,col=sides(coords,cut)
        ids=np.argsort(col).reshape(256,8)
        assert np.all(np.bincount(row)==8) and np.all(np.bincount(col)==8)
        ci,cj=np.triu_indices(8,1)
        left,right=ids[:,ci].ravel(),ids[:,cj].ravel()
        left,right=np.where(row[left]<row[right],left,right),np.where(row[left]<row[right],right,left)
        key=row[left]*256+row[right]
        _,inverse,count=np.unique(key,return_inverse=True,return_counts=True)
        const+=int(np.sum(count==1));keep=count[inverse]>1
        _,group=np.unique(inverse[keep],return_inverse=True)
        terms.append(group+max_groups);max_groups+=int(len(np.unique(group)))
        l_indices.append(left[keep]);r_indices.append(right[keep])
    group=np.concatenate(terms);left=np.concatenate(l_indices);right=np.concatenate(r_indices)
    factor=512/(35*len(coords)**2)
    def evaluate(theta):
        z=np.exp(1j*theta)
        pair=z[left]*z[right].conj()
        overlap=np.bincount(group,weights=pair.real,minlength=max_groups)+1j*np.bincount(group,weights=pair.imag,minlength=max_groups)
        slopes=-2*factor*(overlap[group].conj()*pair).imag
        grad=np.bincount(left,weights=slopes,minlength=len(theta))-np.bincount(right,weights=slopes,minlength=len(theta))
        return factor*(np.vdot(overlap,overlap).real+const),grad
    return evaluate,Fraction(512*const,35*len(coords)**2),const
groups=[('first_disjoint',shifts[intersections.index(0)]),('one_site',np.array([0]*7+[2])),('survivor',shifts[12])]
for label,shift in groups:
    if len(sys.argv)>3 and label!=sys.argv[3]:continue
    coords=np.vstack((words,(words+shift)%4))
    assert len(np.unique(coords,axis=0))==2048
    fun,bound,count=objective(coords)
    rng=np.random.default_rng(7612)
    base=np.pi*(1-signs)/2
    starts=[np.r_[base,base+np.pi/2],np.r_[base,base+np.pi/2]+rng.normal(0,.65,2048),rng.uniform(-np.pi,np.pi,2048)]
    # Compare value and derivative at a general smooth point.
    theta=starts[2]; direction=rng.normal(size=2048); eps=1e-5
    assert abs(fun(theta)[0]-np.mean(direct(coords,np.exp(1j*theta)/np.sqrt(2048))))<1e-11
    assert abs((fun(theta+eps*direction)[0]-fun(theta-eps*direction)[0])/(2*eps)-direction@fun(theta)[1])<1e-8
    trials=[]
    best=np.inf
    for i,theta in enumerate(starts):
        ini=float(fun(theta)[0])
        fit=minimize(fun,theta,method='L-BFGS-B',jac=True,options=dict(maxiter=240,gtol=1e-9,ftol=1e-13))
        score=float(fit.fun)
        trials.append(dict(start=i,initial=ini,loss=score,iterations=int(fit.nit),stop=str(fit.message)))
        if score<best:
            best=score
            best_theta=fit.x.copy()
        print(label,i,score,'bound',str(bound),flush=True)
    costs=direct(coords,np.exp(1j*best_theta)/np.sqrt(2048))
    assert abs(np.mean(costs)-best)<1e-11
    np.savez_compressed(out/(label+'.npz'),coords=coords,theta=best_theta)
    (out/(label+'.json')).write_text(json.dumps(dict(shift=shift.tolist(),seed=7612,singleton_pairs=count,
        equal_magnitude_lower_bound=str(bound),trials=trials,independent_mean=float(np.mean(costs)),cut_costs=costs),indent=2))
