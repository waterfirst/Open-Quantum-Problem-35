"""Independent matrix-free JVP/VJP and scalar-gradient checks in amplitude coordinates."""
from itertools import combinations
from pathlib import Path
import json
import numpy as np

OUT=Path(__file__).resolve().parent
psi=np.load(OUT.parents[0]/'oa1024/phase_recombination/graph-signs.npy')/256
order=[((0,)+c) for c in combinations(range(1,8),3)]
bad=(0,1,3,6)
def split(t,cut):
    perm=cut+tuple(i for i in range(8) if i not in cut)
    return t.reshape((4,)*8).transpose(perm).reshape(256,256)
def undo(m,cut):
    perm=cut+tuple(i for i in range(8) if i not in cut)
    return m.reshape((4,)*8).transpose(np.argsort(perm)).reshape(-1)
def gram_tangent(m,v):
    return v@m.conj().T+m@v.conj().T
def gram_adjoint(m,y):
    return (y+y.conj().T)@m

def run():
    rng=np.random.default_rng(4816)
    grad=[]
    for cut in order:
        m=split(psi,cut)
        g=undo(4*(m@m.T)@m,cut)
        if cut==bad:
            bad_g=g
        else:
            grad.append(g)
    G=np.asarray(grad)
    # Same nonzero singular values as the complex SVD of [G | 0].
    singular=np.linalg.svd(G,compute_uv=False)
    assert np.all(G==psi[None,:]/64) and np.array_equal(bad_g,psi/16)
    norm=float(np.linalg.norm(bad_g-psi*(psi@bad_g)))
    v=rng.normal(size=65536)+1j*rng.normal(size=65536)
    v-=psi*np.vdot(psi,v)
    v/=np.linalg.norm(v)
    j_norm=0.; normal=np.zeros(65536,complex)
    for cut in order:
        if cut==bad:
            continue
        m=split(psi,cut); jv=gram_tangent(m,split(v,cut))
        j_norm+=np.vdot(jv,jv).real
        normal+=undo(gram_adjoint(m,jv),cut)
    normal-=psi*np.vdot(psi,normal)
    assert abs(np.vdot(v,normal).real-j_norm)<1e-12
    # Diagonalize the operator independently by conjugating with the graph sign
    # and the orthonormal Walsh transform on the sixteen bits.
    axis=np.load(OUT.parents[0]/'oa1024/phase_recombination/axis-costs.npy')
    counts=np.delete(axis,order.index(bad),axis=0).sum(axis=0)
    def walsh(z):
        a=z.copy()
        for bit in range(16):
            w=1<<bit
            h=a.reshape(-1,2*w)
            left=h[:,:w].copy(); right=h[:,w:].copy()
            h[:,:w]=left+right;h[:,w:]=left-right
        return a/256
    sign=psi*256
    coeff=walsh(v*sign)
    pred=sign*walsh((coeff.real*counts[0]+1j*coeff.imag*counts[1])/64)
    assert np.linalg.norm(normal-pred)<1e-12
    return dict(scalar_grad_rank=int((singular>1e-8).sum()),
                nonzero_singular_value=float(singular[0]),second_singular_value=float(singular[1]),
                ambient_bad_grad_norm=float(np.linalg.norm(bad_g)),projected_norm=norm,
                matrix_free_rayleigh=float(j_norm),
                relative_operator_error=float(np.linalg.norm(normal-pred)/np.linalg.norm(normal)),
                smallest_positive_matrix_jacobian_singular_value="1/4")
if __name__=='__main__':
    print(json.dumps(run(),indent=2))
