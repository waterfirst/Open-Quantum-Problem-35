"""Bound all two-direction extensions of the cut-repair displacement, then optimize unresolved cases."""
from collections import Counter
import json
import numpy as np
from scipy.optimize import minimize
from check import coefficients, complement_errors, direct_general_state
from witness import HERE
from frames import INDICES, PARITY, original


def run():
    rows,base,graph=original()
    errors=complement_errors(rows)
    fixed=[base[1],base[2],1466]
    plane,_=coefficients(errors,fixed)
    template=np.eye(16,4,dtype=complex)
    a=np.arange(16)
    b=a[:,None]^a
    walsh=1-2*PARITY[a[:,None]&a]
    rng=np.random.default_rng(841604)
    floors=Counter()
    runs,hard=[],[]
    for t in range(1,len(INDICES)):
        if t!=min(plane^t) or t in plane: continue
        basis=fixed+[t]
        labels,n=coefficients(errors,basis)
        floor=int(n[0,0]+np.partition(n.ravel()[1:],2)[:3].sum())
        assert floor<=3
        floors[floor]+=1
        if floor<3:
            hard.append((t,n,labels))
    assert sum(floors.values())==2047
    best=None
    for t,n,labels in hard:
        def evaluate(v):
            raw=v.view(complex).reshape(16,4)
            norm=np.linalg.norm(raw)
            c=raw/norm
            rho=c@c.conj().T
            moments=rho[a,b]@walsh
            cost=float(np.sum(n*np.abs(moments)**2))
            h=np.empty_like(rho)
            h[a,b]=(n*moments)@walsh
            grad=4*(h@c-cost*c)/norm
            return cost,np.ascontiguousarray(grad).ravel().view(float)
        if not runs:
            probe=rng.normal(size=128)
            vec=rng.normal(size=128)
            value,grad=evaluate(probe)
            assert abs((evaluate(probe+1e-6*vec)[0]-evaluate(probe-1e-6*vec)[0])/2e-6-grad@vec)<1e-7
            c=probe.view(complex).reshape(16,4)
            assert abs(value-direct_general_state(c.T/np.linalg.norm(c),labels,graph))<1e-10
        assert abs(evaluate(template.ravel().view(float))[0]-3)<1e-12
        # One fully random start and one finite kick of the original encoding.
        trials=[]
        for width in (None,1.6):
            raw=(rng.normal(size=(16,4))+1j*rng.normal(size=(16,4)))/np.sqrt(32)
            if width is not None:
                raw=template+width*raw
            opt=minimize(evaluate,raw.ravel().view(float),jac=True,method='L-BFGS-B',
                         options={'maxiter':200,'ftol':1e-14,'gtol':1e-8})
            trials.append(float(opt.fun))
            if best is None or opt.fun<best[0]:
                best=(float(opt.fun),t,opt.x.copy(),labels.copy())
        runs.append((t,*trials))
    result=dict(fixed_directions=fixed,seed=841604,spaces=2047,
                lower_bound_histogram={str(k):v for k,v in sorted(floors.items())},
                starts_per_unresolved=2,total_runs=2*len(runs),optimization_35L=runs)
    if best:
        value,t,raw,labels=best
        c=raw.view(complex).reshape(16,4)
        c=c/np.linalg.norm(c)
        dense=direct_general_state(c.T,labels,graph)
        assert abs(dense-value)<1e-10
        result['best_numeric']=dict(extra_label=t,optimized_35L=value,dense_35L=dense)
        if dense<3-1e-9:
            np.savez_compressed(HERE/'improvement.npz',coefficients=c,labels=labels)
    return result


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
