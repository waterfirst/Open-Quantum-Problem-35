"""Rational bounds for independently chosen balanced partners of the published four sheets."""
from fractions import Fraction as F
import json
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"erasure_subspaces"))
from frames import INDICES, PARITY, TRIPLES, erasure_tables, original


def split_bound(r,b):
    # Minimize 140*(q^2/r+(1-q)^2/(4-r))-35+8*b*q*(1-q).
    quadratic=F(140,r)+F(140,4-r)-8*b
    linear=8*b-F(280,4-r)
    constant=F(140,4-r)-35
    q=-linear/(2*quadratic)
    assert quadratic>0 and 0<q<1
    return q,quadratic*q*q+linear*q+constant


def direct_checks(labels,ref,hits):
    # Two different external cosets, plus a sheet entirely inside C. Use the
    # rational unit phase (3+4i)/5 and Gaussian-integer Gram matrices.
    cases=[((labels[0],labels[0]^1),(labels[1],labels[1]^2)),
           ((labels[0],labels[2]),(labels[1],labels[1]^2))]
    reports=[]
    for a,b in cases:
        def amplitudes(pair):
            waves=ref*(1-2*PARITY[np.asarray(pair)[:,None]&INDICES])
            return 5*waves[0]+3*waves[1],4*waves[1]
        ar,ai=amplitudes(a);br,bi=amplitudes(b)
        norm=int(np.sum(ar*ar+ai*ai,dtype=np.int64))
        weight=0
        assert len({i^j for i in a for j in b})==4
        for triple in TRIPLES:
            perm=triple+tuple(i for i in range(7) if i not in triple)
            a1,a2,b1,b2=[v.reshape((4,)*7).transpose(perm).reshape(64,256)
                         for v in (ar,ai,br,bi)]
            re=a1@b1.T+a2@b2.T
            im=a2@b1.T-a1@b2.T
            weight+=int((re.astype(np.int64)**2+im.astype(np.int64)**2).sum())
        direct=F(64*weight,norm**2)
        predicted=F(sum(int(hits[i^j]) for i in a for j in b),4)
        assert direct==predicted
        reports.append(dict(labels=[a,b],pair_cost=str(direct)))
    return reports


def run():
    rows,labels,ref=original()
    assert {i^j for i in labels for j in labels}==set(labels)
    hits=(erasure_tables(rows)>=0).sum(axis=0)
    assert min(hits)==1 and min(hits[~np.isin(INDICES,labels)])==3
    splits=[split_bound(1,F(5,2)),split_bound(2,F(2))]
    assert [v for q,v in splits]==[F(18,5),F(4)]
    return dict(ordered_partner_choices=(4**7)**4,original_plane=labels,
                global_minimum_L='3/35',different_external_cosets_min_pair_cost='5/2',
                internal_external_min_pair_cost='2',
                split_bounds=[dict(split=s,weight=str(q),floor_35L=str(v))
                              for s,(q,v) in zip(('1+3','2+2'),splits)],
                direct_transition_checks=direct_checks(labels,ref,hits))


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
