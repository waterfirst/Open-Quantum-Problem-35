"""Optimize complex coefficients of overlapping graph-basis branches over all 35 cuts."""
from fractions import Fraction
import json
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import hadamard
from dirac_search import AXES, BASE_COST, CUTS, HERE, LABELS, N, PARITY, ROWS, SEED, direct

def xor_sums(basis):
    masks = np.array([0],dtype=int)
    for value in basis:
        masks = np.concatenate([masks,masks^value])
    return masks

def precompute():
    gx=np.zeros(N,np.int32)
    for i,row in enumerate(ROWS):
        gx ^= ((LABELS>>i)&1)*row
    tables=[]
    for cut in CUTS:
        am=sum(3<<(14-2*i) for i in cut)
        bm=65535^am
        x=LABELS[(LABELS&bm)==0]
        images=gx[x]&bm
        mult=len(x)//len(np.unique(images))
        lookup=np.full((N,mult),-1,dtype=np.int32)
        order=np.argsort(images)
        lookup[np.unique(images)] = x[order].reshape(-1,mult)
        tables.append((bm,lookup))
    return tables

def weights(basis,tables):
    labels=xor_sums(basis)
    n=len(labels)
    per_cut=np.zeros((35,n,n),dtype=np.int32)
    for cut,(bm,lookup) in enumerate(tables):
        aa,kk=np.nonzero(lookup[labels&bm]>=0)
        x=lookup[labels[aa]&bm,kk]
        phase=sum(PARITY[x&t]<<j for j,t in enumerate(basis))
        np.add.at(per_cut[cut],(aa,phase),1)
    return per_cut

def optimizer(per_cut):
    w=per_cut.sum(axis=0).astype(float)/35
    n=len(w)
    h=hadamard(n).astype(float)
    idx=np.arange(n)
    shift=idx[:,None]^idx
    def normed(y):
        z=y[:n]+1j*y[n:]
        return z/np.linalg.norm(z)
    def moments(z):
        return (z[shift]*z.conj()[None,:])@h
    def fg(y):
        z=normed(y)
        m=moments(z)
        energy=np.sum(w*(m.real**2+m.imag**2))
        g=4*np.sum(((w*m.conj())@h.T)*z[shift],axis=0)
        g=(g-z*np.vdot(z,g).real)/np.linalg.norm(y)
        return energy-1,np.concatenate([g.real,g.imag])
    def scores(y):
        m=moments(normed(y))
        return (per_cut*(m.real**2+m.imag**2)[None,:,:]).sum(axis=(1,2))-1
    return fg,scores

def exact_snapshot(basis,coeffs,scale):
    # Represent the terminal point by Gaussian integers. The zero-frequency
    # graph amplitude is a discrete Walsh sum, so its normalization is exact.
    r=np.rint(coeffs.real*scale).astype(np.int64)
    i=np.rint(coeffs.imag*scale).astype(np.int64)
    n=len(r)
    w=weights(basis,precompute()).sum(axis=0)
    h=hadamard(n).astype(np.int64)
    shift=np.arange(n)[:,None]^np.arange(n)
    # Use Python integer products for the second squaring to avoid 64-bit overflow.
    re=(r[shift]*r+i[shift]*i)@h
    im=(i[shift]*r-r[shift]*i)@h
    norm=int(r@r+i@i)
    return Fraction(sum(int(a)*(int(b)**2+int(c)**2) for a,b,c in zip(w.ravel(),re.ravel(),im.ravel())),
                    35*norm**2)-1, r, i

def run():
    rng=np.random.default_rng(840416)
    tables=precompute()
    thresholds=np.minimum(*AXES.sum(axis=0))
    cheap=[np.flatnonzero((thresholds<=v)&(LABELS>0)) for v in (7,12,18)]
    hist={}
    best=2.
    best_nontrivial=2.
    best_data=None
    records=[]
    for k,spaces in [(3,140),(4,100),(5,65),(6,28)]:
        n=1<<k
        for s in range(spaces):
            basis=[]
            if s%9==0: basis=[1981,2539,55472]
            elif s%9==1: basis=[80<<6,160<<6]
            allowed=cheap[s%3] if s%4 else LABELS[1:]
            while len(basis)<k:
                t=int(rng.choice(allowed))
                if t not in xor_sums(basis):
                    basis.append(t)
            pc=weights(basis,tables)
            fg,cut_scores=optimizer(pc)
            if s==0:
                y=rng.normal(size=2*n);v=rng.normal(size=2*n)
                obs=(fg(y+1.e-6*v)[0]-fg(y-1.e-6*v)[0])/2.e-6
                assert abs(obs-fg(y)[1]@v)<1.e-7
                # Verify all 35 actual physical matrices for a non-stabilizer input.
                c=rng.integers(-1,2,(2,n))
                ys=np.concatenate([c[0],c[1]])
                group=xor_sums(basis)
                re=np.zeros(N,np.int32); im=re.copy()
                for t,r,j in zip(group,*c):
                    sign=SEED*(1-2*PARITY[LABELS&t]).astype(np.int32)
                    re+=r*sign; im+=j*sign
                assert np.max(np.abs(np.array(direct(re,im),float)-cut_scores(ys)))<2.e-12
            for start in range(4):
                z=rng.normal(size=2*n)
                if start==1: z[n:]=0
                if start==2:
                    # Random phases and unequal amplitudes, a finite displacement.
                    z[:n]*=.65; z[0]+=np.sqrt(n)
                if start==3:
                    # Seed a nonlinear quadratic phase in the syndrome basis.
                    phase=rng.integers(0,2,n)
                    z[:n]=1-2*phase+.2*z[:n];z[n:]*=.2
                first=fg(z)[0]
                opt=minimize(fg,z,jac=True,method="L-BFGS-B",
                             options={"maxiter":220,"gtol":2.e-9,"ftol":1.e-14})
                val=float(opt.fun)
                best=min(val,best)
                if val>3/35+1.e-8 and val<best_nontrivial:best_nontrivial=val
                if best_data is None or val < best_data[0]:
                    out=opt.x[:n]+1j*opt.x[n:]
                    best_data=(val,basis.copy(),out/np.linalg.norm(out))
                hist[(k,start)]=min(hist.get((k,start),2.),val)
                records.append((k,s,start,first,val,int(opt.nit)))
    exact,rr,ii=exact_snapshot(best_data[1],best_data[2],1000000)
    found=exact<Fraction(3,35)
    result=dict(random_seed=840416, spaces_by_dimension={str(k):len({s for j,s,*_ in records if j==k}) for k in (3,4,5,6)},
                search_runs=len(records),max_branches=64,minimum_numeric_loss=best,
                other_terminal_min_above_baseline=best_nontrivial,
                rationalized_best_loss=str(exact),strictly_improves_after_exact_check=found,
                basis=best_data[1],real=rr.tolist(),imag=ii.tolist(),
                minima_grouped={f"{k}/{j}":v for (k,j),v in hist.items()})
    print(json.dumps(result,indent=2))
if __name__=="__main__":
    run()
