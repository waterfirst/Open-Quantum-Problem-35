"""Minimize a seven-site transition frame over exact AME-preserving two-label arcs."""
from collections import Counter
import json
import numpy as np
from frames import INDICES, PARITY, TRIPLES, circulant, erasure_tables, original


def scan(rows):
    x = erasure_tables(rows).astype(np.int32)
    occurs = x>=0
    h = occurs.sum(axis=0)
    def signed_counts(mask):
        return (occurs*(1-2*PARITY[x&mask])).sum(axis=0)
    self_sign = signed_counts(INDICES)
    eligible = np.flatnonzero(np.abs(self_sign)==h)
    hist, nullities = Counter(), Counter()
    zero_frames=[]
    for t in eligible:
        if t==0:
            continue
        eta = -1 if self_sign[t]>0 else 1
        # The two eigenvalues on each label pair are extremal either at the
        # original sheets or at balanced mixing. Our graph has no uncovered label.
        f = signed_counts(t)
        mate = INDICES^t
        double = h+h[mate]-np.abs(f+eta*f[mate])
        assert np.all(double>=0) and np.all(double%2==0)
        minimum = min(int(h.min()),int(double.min())//2)
        hist[minimum]+=1
        nzero = int(np.count_nonzero(double==0))//2
        nullities[nzero]+=1
        if nzero:
            zero_frames.append(dict(mask=int(t),phase="i" if eta==-1 else "1",nullity=nzero))
    return dict(eligible_masks=len(eligible)-1,minimum_over_angle_histogram=dict(sorted(hist.items())),
                balanced_nullity_histogram=dict(sorted(nullities.items())),zero_frames=zero_frames)


def direct_check(rows, graph, t):
    from fractions import Fraction
    tables=erasure_tables(rows)
    occurs=tables>=0
    hits=occurs.sum(axis=0)
    signed=(occurs*(1-2*PARITY[tables&t])).sum(axis=0)
    assert abs(signed[t])==hits[t]
    eta=-1 if signed[t]>0 else 1
    root=1j if eta==-1 else 1
    w=lambda n: graph*(1-2*PARITY[INDICES&n])
    u=3*w(0)+4*root*w(t)
    # Probe the 2x2 block at labels l,l xor t with a genuinely complex superposition.
    l=int(np.flatnonzero((hits+hits[INDICES^t]-abs(signed+eta*signed[INDICES^t]))==
                          np.min(hits+hits[INDICES^t]-abs(signed+eta*signed[INDICES^t])))[0])
    v=w(l)+(1+1j)*w(l^t)
    norm=int(np.vdot(u,u).real)*int(np.vdot(v,v).real)
    weight=0
    for triple in TRIPLES:
        perm=triple+tuple(i for i in range(7) if i not in triple)
        a,b=[state.reshape((4,)*7).transpose(perm).reshape(64,256) for state in (u,v)]
        # All amplitudes are Gaussian integers. Accumulate the two integer parts separately.
        ar,ai,br,bi=[v.astype(np.int32) for v in (a.real,a.imag,b.real,b.imag)]
        rr=ar@br.T+ai@bi.T
        ri=ai@br.T-ar@bi.T
        weight+=sum(int(x)**2 for x in rr.flat)+sum(int(x)**2 for x in ri.flat)
    direct=Fraction(64*weight,norm)
    m=l^t
    # In units of 1/25 the diagonal is 9*h[l]+16*h[m] and the reversed pair.
    off=12*(np.conj(root)*signed[l]+root*signed[m])
    expected=Fraction(int(9*hits[l]+16*hits[m]+2*(16*hits[l]+9*hits[m])
                          +2*round((off*(1+1j)).real)),75)
    assert direct==expected
    return dict(mask=t, label=l, norm_squared_transition_sum_scaled_64=str(direct))


if __name__=='__main__':
    rows,labels,ref=original()
    print(json.dumps(dict(published=scan(rows),circulant_112=scan(circulant((1,1,2))),
                          direct_checks=[direct_check(rows,ref,t) for t in labels[1:]]),indent=2))
