"""Release all 65,536 complex amplitudes after preparing finite Dirac/graph mixtures."""
from fractions import Fraction
from pathlib import Path
import json
import sys
import numpy as np
from scipy.optimize import minimize
from dirac_search import HERE, CUTS, SEED, N, make_generators
from competing_cuts import as_real, as_complex

ORDERS = [(c+tuple(i for i in range(8) if i not in c)) for c in CUTS]
INVERSES = [np.argsort(p) for p in ORDERS]

def objective(y):
    z=as_complex(y);norm=np.linalg.norm(z)
    t=(z/norm).reshape((4,)*8)
    grad=np.zeros_like(t)
    energy=0.
    for perm,inv in zip(ORDERS,INVERSES):
        a=t.transpose(perm).reshape(256,256)
        g=a@a.conj().T
        g.flat[::257]-=1/256
        energy+=np.vdot(g,g).real
        grad+=((g@a).reshape((4,)*8)).transpose(inv)
    v=t.ravel()
    h=grad.ravel()*(4*256/35)
    return energy*256/35, as_real((h-v*np.vdot(v,h).real)/norm)

def exact(z):
    z=z/np.linalg.norm(z)
    scale=1<<20
    r=np.rint(z.real*scale).astype(np.int64)
    i=np.rint(z.imag*scale).astype(np.int64)
    norm=int(r@r+i@i)
    # Each Gram entry is <= norm. Square in Python arbitrary-precision integers.
    total=0
    for p in ORDERS:
        a=r.reshape((4,)*8).transpose(p).reshape(256,256)
        b=i.reshape((4,)*8).transpose(p).reshape(256,256)
        at,bt=a.T.copy(),b.T.copy()
        rr=a@at+b@bt;ri=b@at-a@bt
        total+=sum(int(v)**2 for v in rr.ravel())+sum(int(v)**2 for v in ri.ravel())
    return Fraction(256*total,35*norm**2)-1,r,i

def main():
    rng=np.random.default_rng(840404)
    encoded=json.loads((HERE/'result.json').read_text())['encoded_labels']
    dirac,_=make_generators(encoded);dirac/=np.linalg.norm(dirac)
    base=SEED.astype(complex)/256
    t=base.reshape((4,)*8)
    starts=[('dirac',dirac,.09),('dirac_and_two_permutations',dirac+(.4+.3j)*t.swapaxes(0,4).ravel()+.4j*t.swapaxes(1,5).ravel(),.18),
            ('three_different_defect_states',base+.8j*t.swapaxes(0,5).ravel()+(.5+.4j)*t.swapaxes(1,2).ravel(),.20)]
    runs=[];best=2.;best_z=None
    for label,start,kick in starts:
        z=start/np.linalg.norm(start)+kick*(rng.normal(size=N)+1j*rng.normal(size=N))/np.sqrt(2*N)
        y=as_real(z)
        initial,grad=objective(y)
        if not runs:
            v=rng.normal(size=len(y));v/=np.linalg.norm(v)
            fd=(objective(y+1.e-5*v)[0]-objective(y-1.e-5*v)[0])/2.e-5
            assert abs(fd-grad@v)<1.e-7
        result=minimize(objective,y,jac=True,method="L-BFGS-B",
                        options=dict(maxiter=130,maxcor=7,gtol=1.e-9,ftol=1.e-14))
        print(label,initial,result.fun,result.nit,flush=True,file=sys.stderr)
        runs.append(dict(start=label,kick=kick,initial=initial,loss=float(result.fun),
                         steps=int(result.nit),evaluations=int(result.nfev),reason=result.message))
        if result.fun<best:best=float(result.fun);best_z=as_complex(result.x)
    score,r,i=exact(best_z)
    if score<Fraction(3,35):
        np.savez_compressed(HERE/'unrestricted-improved.npz',real=r,imag=i)
    print(json.dumps(dict(random_seed=840404,complex_amplitudes=N,maxiter=130,runs=runs,
                         best_terminal=best,exact_after_rounding=str(score),
                         strictly_below=score<Fraction(3,35)),indent=2))
if __name__=='__main__':
    main()
