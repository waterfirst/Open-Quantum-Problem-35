"""Spot-check general two-arm recombination directly on all 35 tensor flattenings."""
from geometry import cuts
from pathlib import Path
import json, numpy as np,sys

out=Path(sys.argv[2]); base=np.load(out/'graph-signs.npy')/256
rng=np.random.default_rng(117)
A=[s for s in cuts if 0 in s]
def losses(v):
    values=[]
    for a in A:
        b=tuple(i for i in range(8) if i not in a)
        m=v.reshape((4,)*8).transpose(a+b).reshape(256,256)
        rho=m@m.conj().T
        values.append(256*np.vdot(rho,rho).real-1)
    return np.asarray(values)
scores=np.load(out/'axis-costs.npy')
largest=0
for t in [6757,*rng.integers(1,65536,5)]:
    t=int(t)
    flip=np.array([1-2*((i&t).bit_count()%2) for i in range(65536)])
    v=base*flip
    for j,c in enumerate((1,1j)):
        assert np.allclose(losses((base+c*v)/np.sqrt(2)),scores[:,j,t],rtol=0,atol=1e-11)
    theta,phase=rng.uniform(0,np.pi,2)
    expected=(np.sin(theta)*np.cos(phase))**2*scores[:,0,t]+(np.sin(theta)*np.sin(phase))**2*scores[:,1,t]+np.cos(theta)**2*losses(base)
    observed=losses(np.cos(theta/2)*base+np.exp(1j*phase)*np.sin(theta/2)*v)
    largest=max(largest,float(abs(expected-observed).max()))
assert largest<1e-10
print('six masks, both axes and general complex settings, maximum error',largest)
(out/'interference-check.json').write_text(json.dumps(dict(mask_count=6,max_error=largest)))
