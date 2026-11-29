"""Mix exact 3/35 candidates with defects on different cuts, then vary all OA amplitudes."""
from fractions import Fraction
from itertools import combinations
import json,sys
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import orth
from dirac_search import HERE
sys.path.insert(0,str(HERE.parent/'four_copy_and_phases'))
from hadamard_phases import load_support
from quadratic_supports import M, character_masks


def seed_states(words,original,cuts,blocks):
    coords=words[:,:5]
    omega=M[2,coords]@np.array([256,64,16,4,1])
    def direction(c):return np.flatnonzero(np.all(words[:,c]==0,axis=1))[1]
    u=np.array([direction(c) for c in cuts])
    v=np.array([direction(tuple(i for i in range(8) if i not in c)) for c in cuts])
    field=[]; herm=[]
    for i,j in combinations(range(5),2):
        for a in (1,2):
            field.append(M[a,M[coords[:,i],coords[:,j]]]>>1)
            herm.append(M[a,M[coords[:,i],M[coords[:,j],coords[:,j]]]]>>1)
    herm.extend((coords[:,i]!=0).astype(int) for i in range(5))
    af,ma,ia=character_masks(field,u,v,omega[v])
    bh,mb,ib=character_masks(herm,u,v,omega[v])
    states=[original]
    for k in range(35):
        bit=1<<k
        desired=((1<<35)-1)^bit^mb
        pos=np.searchsorted(ma,desired)
        valid=(ma[np.minimum(pos,len(ma)-1)]==desired)&((mb&bit)==0)
        for j in np.flatnonzero(valid):
            parity=np.zeros(1024,int)
            for terms,mask in ((af,ia[pos[j]]),(bh,ib[j])):
                for i,term in enumerate(terms):
                    if int(mask)>>i&1:parity^=term
            state=1-2*parity
            small=state[blocks]
            residual=small@small.swapaxes(-1,-2)-4*np.eye(4,dtype=int)
            cost=(residual**2).sum(axis=(1,2,3))
            assert cost[k]==3*4096 and cost.sum()==3*4096
            states.append(state)
    return np.stack(states)


def as_complex(y):
    r,i=np.split(y,2)
    return r+1j*i


def as_real(z):
    return np.r_[z.real,z.imag]


def full_fg(y,blocks):
    z=as_complex(y)
    norm=np.linalg.norm(z)
    z=z*32/norm
    m=z[blocks]
    residual=m@m.conj().swapaxes(-1,-2)-4*np.eye(4)
    energy=np.vdot(residual,residual).real/(35*4096)
    g=(residual@m).ravel()*4/(35*4096)
    idx=blocks.ravel()
    grad=np.bincount(idx,weights=g.real)+1j*np.bincount(idx,weights=g.imag)
    grad=(grad-z*(np.vdot(z,grad).real/1024))*(32/norm)
    return energy,as_real(grad)


def exact_scores(z,blocks):
    # Independent integers after rounding a normalized candidate.
    z=z/np.linalg.norm(z)
    a=np.rint(z.real*1000000).astype(np.int64)
    b=np.rint(z.imag*1000000).astype(np.int64)
    norm=int(a@a+b@b)
    x,y=a[blocks],b[blocks]
    xt,yt=x.swapaxes(-1,-2),y.swapaxes(-1,-2)
    rr=x@xt+y@yt
    ri=y@xt-x@yt
    return [Fraction(256*sum(int(v)**2 for v in np.r_[g.ravel(),h.ravel()]),norm**2)-1 for g,h in zip(rr,ri)]


def main():
    rng=np.random.default_rng(840412)
    words,original,cuts,blocks=load_support()
    seeds=seed_states(words,original,cuts,blocks)
    # Orthonormalization allows optimization with arbitrary unequal, complex coefficients.
    basis=orth(seeds.T)
    dim=basis.shape[1]
    # Precompute the quartic form on this subspace by contracting physical matrices.
    values=(32*basis.T)[:,blocks]
    pairs=values[:,None]@values[None,:].swapaxes(-1,-2)
    flattened=pairs.reshape(dim*dim,-1)
    quartic=(flattened@flattened.T).reshape((dim,)*4)/(35*4096)
    def reduced(y):
        coeff=as_complex(y);norm=np.linalg.norm(coeff);q=coeff/norm
        w=(np.outer(q,q.conj()).ravel()@quartic.reshape(dim*dim,-1)).reshape(dim,dim)
        g=4*(w@q)
        energy=np.vdot(q,g).real/4
        return energy-1,as_real((g-4*energy*q)/norm)
    check=rng.normal(size=2*dim);v=rng.normal(size=len(check))
    e,g=reduced(check)
    e2,g2=full_fg(as_real(basis@as_complex(check)),blocks)
    assert abs(e-e2)<1e-10
    assert abs((reduced(check+1e-6*v)[0]-reduced(check-1e-6*v)[0])/2e-6-g@v)<1e-6
    assert np.max(abs(g-as_real(basis.T@as_complex(g2))))<1e-8
    attempts=[]; widened=[]
    best=2.; candidate=None
    for trial in range(96):
        initial=rng.normal(size=2*dim)
        if trial%3==0:initial[dim:]=0
        reduced_opt=minimize(reduced,initial,jac=True,method='L-BFGS-B',options=dict(maxiter=350,ftol=2e-14,gtol=2e-10))
        attempts.append(float(reduced_opt.fun))
        z=basis@as_complex(reduced_opt.x)
        z/=np.linalg.norm(z)
        if trial%3:continue
        # Release all 1,024 complex amplitudes. Seed several basins and perturb on a finite scale.
        if trial%9==0:z=basis@as_complex(initial);z/=np.linalg.norm(z)
        kick=(.05,.35,.80,1.5)[(trial//3)%4]
        z+=kick*(rng.normal(size=1024)+1j*rng.normal(size=1024))/np.sqrt(2048)
        run=minimize(full_fg,as_real(z),args=(blocks,),jac=True,method="L-BFGS-B",
                     options=dict(maxiter=325,ftol=2e-14,gtol=2e-9))
        widened.append(float(run.fun))
        if run.fun<best:
            best=float(run.fun);candidate=as_complex(run.x)
    exact=exact_scores(candidate,blocks)
    if sum(exact)/35<Fraction(3,35):
        np.save(HERE/'competing-improved.npy',candidate/np.linalg.norm(candidate),allow_pickle=False)
    print(json.dumps(dict(seed=840412,candidate_seeds=len(seeds),complex_span_dimension=dim,
            distinct_defect_cuts=12,span_runs=len(attempts),best_span_loss=min(attempts),
            free_amplitude_runs=len(widened),best_free_amplitude_loss=best,
            exact_loss_after_rounding=str(sum(exact)/35),exactly_below=sum(exact)/35<Fraction(3,35),
            span_above_1e_8=sum(v>3/35+1e-8 for v in attempts),
            free_above_1e_8=sum(v>3/35+1e-8 for v in widened)),indent=2))
if __name__=='__main__':main()
