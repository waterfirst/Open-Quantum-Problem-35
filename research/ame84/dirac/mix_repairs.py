"""Release the amplitudes of every graph-basis label appearing in the 14 tied repairs."""
from itertools import combinations
from fractions import Fraction
import json
import numpy as np
from scipy.optimize import minimize
from scipy.sparse import coo_matrix
from dirac_search import HERE, SEED, PARITY, LABELS, graph_flips, direct
from overlapping_modes import precompute
from competing_cuts import as_complex,as_real

def build(labels):
    n=len(labels); xor=np.bitwise_xor.outer(labels,labels).ravel()
    rows=[];cols=[];weights=[]
    tables=precompute()
    for t in np.unique(xor):
        entries=np.flatnonzero(xor==t)
        x=np.concatenate([lookup[int(t)&bm] for bm,lookup in tables])
        x=x[x>=0]
        chars=(1-2*PARITY[np.bitwise_and.outer(x,labels[entries%n])])
        g=chars.T@chars
        i,j=np.nonzero(g)
        rows.extend(entries[i]);cols.extend(entries[j]);weights.extend(g[i,j])
    return coo_matrix((weights,(rows,cols)),shape=(n*n,n*n)).tocsr()

def main():
    p=json.loads((HERE/'planes.json').read_text())['repaired_planes']
    labels=np.unique([s for a,b in p for s in (0,a,b,a^b)])
    n=len(labels); W=build(labels)
    def fg(y):
        z=as_complex(y);norm=np.linalg.norm(z);z=z/norm
        v=np.outer(z.conj(),z)
        h=(W@v.ravel()).reshape(n,n)/35
        e=np.vdot(v,h).real
        return e-1, as_real(4*(h.conj()@z-e*z)/norm)
    seeds=[]
    for a,b in p:
        c=np.zeros(n)
        c[np.searchsorted(labels,[0,a,b,a^b])]=[.5,.5,.5,-.5]
        seeds.append(c)
        assert abs(fg(as_real(c))[0]-3/35)<1e-13
    seeds=np.stack(seeds)
    rng=np.random.default_rng(14561247)
    y=rng.normal(size=2*n);v=rng.normal(size=2*n)
    assert abs((fg(y+1e-6*v)[0]-fg(y-1e-6*v)[0])/2e-6-fg(y)[1]@v)<1e-7
    diag=rng.integers(-2,3,size=(2,n))
    re=np.zeros(65536,np.int32);im=re.copy()
    for s,a,b in zip(labels,*diag):
        term=graph_flips(s)
        re+=a*term;im+=b*term
    assert abs(float(sum(direct(re,im))/35)-fg(np.r_[diag[0],diag[1]])[0])<1e-12
    vals=[];best=3.;coeff=None
    for i in range(512):
        if i%3==0:
            z=rng.normal(size=n)+1j*rng.normal(size=n)
        else:
            active=rng.choice(len(seeds),2+i%8,replace=False)
            z=(rng.normal(size=len(active))+1j*rng.normal(size=len(active)))@seeds[active]
            z+=rng.uniform(.05,.4)*(rng.normal(size=n)+1j*rng.normal(size=n))
        opt=minimize(fg,as_real(z),jac=True,method='L-BFGS-B',options=dict(maxiter=400,ftol=1e-14,gtol=1e-9))
        vals.append(float(opt.fun))
        if opt.fun<best:best=float(opt.fun);coeff=as_complex(opt.x)/np.linalg.norm(opt.x)
    r=np.rint(coeff.real*1e6).astype(np.int64);i=np.rint(coeff.imag*1e6).astype(np.int64)
    vr=(np.outer(r,r)+np.outer(i,i)).ravel();vi=(np.outer(r,i)-np.outer(i,r)).ravel()
    def form(v):return sum(int(a)*int(b) for a,b in zip(v,W@v))
    norm=int(r@r+i@i)
    exact=Fraction(form(vr)+form(vi),35*norm**2)-1
    print(json.dumps(dict(repaired_planes=len(p),label_count=n,seed=14561247,
        seed_span_rank=int(np.linalg.matrix_rank(seeds)),all_labels_free=True,starts=len(vals),
        minimum_numeric=best,exact_after_rounding=str(exact),strictly_below=exact<Fraction(3,35),
        labels=labels.tolist(),rounded_real=r.tolist(),rounded_imag=i.tolist()),indent=2))
if __name__=='__main__':main()
