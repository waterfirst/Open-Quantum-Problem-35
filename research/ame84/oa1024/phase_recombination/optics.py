"""Fourier phase plates on the two coordinates of the deficient cut."""
from geometry import source, words
from pathlib import Path
from itertools import combinations
from fractions import Fraction
import numpy as np, sympy as sp, json,sys
out=Path(sys.argv[2]); signs=np.load(out/'quadratic-signs.npy')
data=json.load(open(source/'result.json'))['cuts']
by_word={tuple(w):i for i,w in enumerate(words)}
idx=np.array([by_word[tuple(w)] for w in np.load(source/'support.npy')])[np.array([c['phase_blocks'] for c in data])]
bad=next(i for i,c in enumerate(data) if np.max(abs((signs[idx[i]]@signs[idx[i]].transpose(0,2,1))-4*np.eye(4)))>0)
s=signs[idx]
def cut_scores(z):
    R=z@z.conj().swapaxes(-1,-2)-4*np.eye(4)
    return np.sum(np.abs(R)**2,axis=(1,2,3))
pairs=list(combinations(range(4),2))
def cos_polynomial(paths):
    p=paths[idx];coeff=np.zeros(19,dtype='int64');coeff[0]=48*35*64
    for i,j in pairs:
        for k,l in pairs:
            freq=np.abs(p[:,:,i,k]-p[:,:,j,k]-p[:,:,i,l]+p[:,:,j,l])
            weight=s[:,:,i,k]*s[:,:,j,k]*s[:,:,i,l]*s[:,:,j,l]
            np.add.at(coeff,freq.ravel(),4*weight.ravel())
    return coeff
x=sp.symbols('x')
def test_pair(i,j):
    r,c=words[:,i],words[:,j]
    path=r*c
    z=(np.array([1,1j,-1,-1j])[(path%4)[idx]])*s
    loss=cut_scores(z)
    # Gaussian-integer sums and absolute squares stay small and exactly representable.
    units=np.rint(loss).astype(int)
    assert np.allclose(units,loss)
    if units[bad]:return None
    coeff=cos_polynomial(path)
    poly=sp.Poly(sum(int(k)*sp.chebyshevt(h,x) for h,k in enumerate(coeff)),x)
    assert poly.eval(0)==sum(units) and poly.eval(1)==3*4096
    delta=sp.Poly(poly.as_expr()-3*4096,x)
    # Isolate exactly on [-1,1], then sample each sign interval at a rational point.
    roots=delta.intervals(eps=sp.Rational(1,10**12),inf=-1,sup=1) if not delta.is_zero else []
    endpoints=[(sp.Integer(-1),sp.Integer(-1))]+[r for r,_ in roots]+[(sp.Integer(1),sp.Integer(1))]
    assert all(a[1]<=b[0] for a,b in zip(endpoints,endpoints[1:]))
    samples=[(a[1]+b[0])/2 for a,b in zip(endpoints,endpoints[1:]) if a[1]<b[0]]
    improves=any(delta.eval(y)<0 for y in samples) or min(delta.eval(-1),delta.eval(1))<0
    return dict(coordinates=[i+1,j+1],quarter_wave_pass=int(np.sum(units==0)),
                quarter_wave_loss=str(Fraction(int(sum(units)),4096*35)),improves_at_any_delay=bool(improves),
                integer_cosine_coefficients=coeff.tolist())
res=[]
for i in data[bad]['A']:
    for j in data[bad]['B']:
        entry=test_pair(i-1,j-1)
        if entry:res.append(entry)
print([(d['coordinates'],d['quarter_wave_pass'],d['quarter_wave_loss'],d['improves_at_any_delay']) for d in res])
json.dump(res,open(out/'optical-delay.json','w'),indent=2)
