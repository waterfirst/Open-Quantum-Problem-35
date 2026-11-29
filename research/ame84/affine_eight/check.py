"""Reproduce the exhaustive search, and cross-check it using four-site Pauli counts."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, prod
from pathlib import Path
import json
import subprocess
import tempfile

import numpy as np
from witness import HERE, direct, graph_state, graph_directions, real_graph_rows, sheets
from frames import DIM, INDICES, PARITY, TRIPLES, circulant, erasure_tables, original


def complement_errors(rows):
    # Retain duplicates: identical Paulis in different four-site subsystems contribute separately.
    shifts, flips = [], []
    for triple in TRIPLES:
        d = x = np.zeros(1,dtype=np.int32)
        for site in set(range(7))-set(triple):
            for bit in (2*(6-site),2*(6-site)+1):
                d=np.r_[d,d^(1<<bit)]
                x=np.r_[x,x]
                d=np.r_[d,d^rows[bit]]
                x=np.r_[x,x^(1<<bit)]
        shifts.append(d[1:]);flips.append(x[1:])  # exclude the physical identity
    shifts=np.concatenate(shifts)
    flips=np.concatenate(flips)[np.argsort(shifts)]
    return np.split(flips,np.cumsum(np.bincount(shifts,minlength=DIM))[:-1])


def coefficients(errors,basis):
    labels=np.array([0])
    for v in basis:
        labels=np.r_[labels,labels^v]
    dim=len(labels)
    assert len(np.unique(labels))==dim
    coefficients=np.empty((dim,dim),dtype=np.int32)
    for delta,v in enumerate(labels):
        flips=errors[v]
        char=sum(PARITY[flips&w]<<j for j,w in enumerate(basis))
        coefficients[delta]=np.bincount(char,minlength=dim)
    return labels,coefficients


def direct_general_state(c,labels,graph):
    waves=graph*(1-2*PARITY[labels[:,None]&INDICES])/128
    psi=(c@waves).reshape((4,)*8)
    loss=0.
    for triple in TRIPLES:
        order=(0,)+tuple(i+1 for i in triple)+tuple(i+1 for i in range(7) if i not in triple)
        mat=psi.transpose(order).reshape(256,256)
        gram=mat@mat.conj().T-np.eye(256)/256
        loss+=256*np.vdot(gram,gram).real
    return loss


def cross_check(rows,graph,base=None):
    errors=complement_errors(rows)
    rng=np.random.default_rng(840830)
    example=[int(i) for i in rng.choice(INDICES[1:],3,replace=False)]
    labels,coef=coefficients(errors,example)
    c=rng.normal(size=(4,8))+1j*rng.normal(size=(4,8))
    c/=np.linalg.norm(c)
    sigma=c.T@c.conj()
    total=0.
    for d,z in product(range(8),repeat=2):
        a=np.arange(8)
        expect=np.sum((1-2*PARITY[a&z])*sigma[a,a^d])
        total+=coef[d,z]*abs(expect)**2
    dense=direct_general_state(c,labels,graph)
    assert abs(dense-total)<2e-10
    # The complementary four-site expansion supplies all 63 costs independently.
    # Verify its minimum with a dense contraction of an extremizing state.
    d,z=divmod(int(np.argmin(coef.ravel()[1:]))+1,8)
    a=np.arange(8)
    mat=np.zeros((8,8),complex)
    mat[a^d,a]=(1j**((d&z).bit_count()))*(1-2*PARITY[a&z])
    eig,vec=np.linalg.eigh(mat)
    exact=int(coef[0,0]+coef[d,z])
    extremum=direct_general_state(vec[:,eig>0].T/2,labels,graph)
    assert abs(extremum-exact)<2e-10
    check=dict(seed=840830,support=labels.tolist(),random_dense_35L=dense,
               pauli_expansion_35L=total,exact_support_minimum_35L=exact,
               minimizing_dense_35L=extremum)
    if base is not None:
        plane=np.array(base)
        extensions=Counter()
        for t in range(1,DIM):
            if t in base or t!=min(plane^t): continue
            _,n=coefficients(errors,[base[1],base[2],t])
            extensions[int(n[0,0]+n.ravel()[1:].min())]+=1
        assert sum(extensions.values())==4095
        check['all_extensions_of_published_plane']=dict(extensions)
    return check


def optimum_patterns(fields):
    # All surviving patterns in this search have constant weighted degree.
    # The matrix H is a positive-semidefinite Gram of four-site marginals,
    # hence uniform weights give the global minimum in these cases.
    base,*edges=fields
    degree=[0]*4
    for (i,j),h in zip(combinations(range(4),2),edges):
        degree[i]+=h; degree[j]+=h
    if len(set(degree))!=1:
        raise ValueError("nonregular survivor: minimize its simplex quadratic explicitly")
    return str((Fraction(base)+Fraction(sum(edges),2))/35)


def classify_circulants():
    passing={w for w in product(range(4),repeat=3) if erasure_tables(circulant(w)) is not None}
    orbits={}
    for w in ((1,1,2),(1,2,3)):
        orbit=set()
        for j in range(3):
            rotated=w[j:]+w[:j]
            for perm in permutations((1,2,3)):
                f=(0,)+perm
                orbit.add(tuple(f[i] for i in rotated))
        assert orbit<=passing
        passing-=orbit
        orbits[str(w)]=len(orbit)
    assert not passing
    return orbits


def main():
    rows,base,ref=original()
    result=dict(linear_supports_per_seed=prod(DIM-(1<<j) for j in range(3))//168,
                translates_per_linear_support=DIM//8,
                nonlinear_supports_per_seed=(2*(DIM-1)+1)*comb(DIM,4),
                circulant_class_sizes=classify_circulants(),seeds={})
    with tempfile.TemporaryDirectory() as temp:
        exe=Path(temp)/'enumerate'
        subprocess.run(['c++','-std=c++20','-O3','-march=native',str(HERE/'enumerate.cpp'),'-o',str(exe)],check=True)
        for name,g,v in [('published',rows,ref),('circulant_112',circulant((1,1,2)),None),
                         ('circulant_123',circulant((1,2,3)),None)]:
            if v is None: v=graph_state(g)
            path=Path(temp)/'table'
            np.savetxt(path,erasure_tables(g).T,fmt='%d')
            with path.open() as f:
                lines=subprocess.check_output([str(exe),'3',str(TRIPLES.index((0,2,5)))],stdin=f,text=True).splitlines()
            frames,within,pairs=map(int,lines[0].split())
            stats=[];numerator=None
            for row in lines[1:5]:
                s,diagonal,mixed,repaired,t,eta,a,b,base_cost,cut=map(int,row.split())
                stats.append(dict(numerator=s,diagonal_planes=diagonal,mixed_plane_classes=mixed,
                                  repaired_representatives=repaired))
                if (diagonal or mixed) and numerator is None:
                    numerator=s
                    tags=[0,a,b,a^b]
                    winner=direct(v,t,eta,tags)
                    assert Fraction(winner['loss'])==Fraction(s,35)
                    assert Fraction(winner['cuts']['1247']['score'])==cut
                    winner['coset_origin_diagonal_penalty']=base_cost
                    if name=='circulant_112':
                        assert all(Fraction(cut['cross']) == 0 for cut in winner['cuts'].values())
                        out=HERE/'circulant-optimum.npz'
                        real,imag=sheets(v,t,eta,tags)
                        np.savez_compressed(out,real=real.astype(np.int8).reshape((4,)*8),
                                           imag=imag.astype(np.int8).reshape((4,)*8),
                                           normalization_squared=np.int64(winner['normalization_squared']))
                        directions=graph_directions(real_graph_rows(g,t,tags))
                        winner['two_graph_word_axis_counts']=directions['counts_at_or_below_3']
            assert numerator is not None
            patterns=[]
            for row in lines[5:]:
                fields=list(map(int,row.split()[1:]))
                p=fields[:7]
                patterns.append(dict(diagonal_excess=p[0],edge_costs=p[1:],representatives=fields[7],
                                     best_loss=optimum_patterns(p),example=fields[8:]))
            minimum=min(Fraction(p['best_loss']) for p in patterns)
            result['seeds'][name]=dict(frames=frames,retained_frames=within,competitive_plane_tests=pairs,
                                      histogram_through_3=stats,best_affine_loss=winner['loss'],
                                      best_nonlinear_loss=str(minimum),quartet_patterns=patterns,winner=winner,
                                      independent=cross_check(g,v,base if name=='published' else None))
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
