"""Exact quarter-phase scan on four pairs of graph labels, with dense integer witnesses."""
from fractions import Fraction
from itertools import product
import json
import numpy as np
from frames import INDICES, PARITY, TRIPLES, erasure_tables, original


def phase_coefficients(labels):
    phases = np.asarray(list(product(range(4), repeat=4)))
    gamma = np.array([1,0,-1,0], dtype=np.int32)
    differences = np.bitwise_xor.outer(labels,labels)
    coeff = []
    for d in labels:
        a,b = np.where(differences==d)
        coeff += [gamma[(phases[:,a]-phases[:,b])%4].sum(axis=1),
                  gamma[(phases[:,a]+phases[:,b])%4].sum(axis=1)]
    return phases,np.asarray(coeff,dtype=np.int32)


def costs(tables, labels, masks, coeff, diagonal=False):
    # Scale by 8 to keep every contribution to the unaveraged cut penalty integral.
    constant = np.zeros(len(masks),np.int32)
    terms = []
    for d in labels:
        for delta in (np.full_like(masks,d),masks^d):
            x = tables[:,delta].astype(np.int32)
            occurs = (x>=0) & (delta!=0)
            if diagonal and d!=0:
                occurs[:] = False
            constant += 4*np.sum(occurs,axis=0).astype(np.int32)
            terms.append(np.sum(occurs*(1-2*PARITY[x&masks]),axis=0))
    return constant[:,None]+np.asarray(terms,dtype=np.int32).T@coeff


def check(labels,t,phases,ref):
    # Each sheet has norm sqrt(2*4^7) before normalization.
    w = ref*(1-2*PARITY[np.asarray(labels)[:,None]&INDICES])
    waves = (1-2*PARITY[t&INDICES])*w
    roots_re,roots_im = (1,0,-1,0),(0,1,0,-1)
    real = np.stack([w[a]+roots_re[p]*waves[a] for a,p in enumerate(phases)])
    imag = np.stack([roots_im[p]*waves[a] for a,p in enumerate(phases)])
    norm = int(np.sum(real[0]**2+imag[0]**2))
    details = {}
    for triple in TRIPLES:
        perm = (0,)+tuple(i+1 for i in triple)+tuple(i+1 for i in range(7) if i not in triple)
        a,b = [m.reshape((4,)*8).transpose(perm).reshape(4,64,256) for m in (real,imag)]
        at,bt = a[None,:].swapaxes(-1,-2),b[None,:].swapaxes(-1,-2)
        rr = a[:,None]@at+b[:,None]@bt
        ri = b[:,None]@at-a[:,None]@bt
        rr[np.arange(4),np.arange(4)]-=np.eye(64,dtype=np.int32)*(norm//64)
        weights = (rr.astype(np.int64)**2+ri.astype(np.int64)**2).sum(axis=(-2,-1))
        diag = int(weights.trace())
        np.fill_diagonal(weights,0)
        cross = int(weights.sum())
        details[''.join(str(i+2) for i in triple)] = dict(
            diagonal=str(Fraction(16*diag,norm**2)),cross=str(Fraction(16*cross,norm**2)),
            nonzero_cross_blocks=int(np.count_nonzero(weights)),
            max_cross_norm_squared=str(Fraction(int(weights.max()),norm**2)))
    scores = [Fraction(r['diagonal'])+Fraction(r['cross']) for r in details.values()]
    return dict(mask=int(t),quarter_phases=list(map(int,phases)),loss=str(sum(scores)/35),
                worst_cut_penalty=str(max(scores)),cut_penalties=details)


def scan():
    rows,labels,ref=original()
    tables=erasure_tables(rows)
    masks=np.setdiff1d(INDICES,labels)
    phases,coeff=phase_coefficients(labels)
    bad=TRIPLES.index((0,2,5))
    best,best_repair=None,None
    best_target=best_cross=None
    strict_count=repairs=ties=0
    for batch in np.array_split(masks,32):
        scores=costs(tables,labels,batch,coeff)
        bad_scores=costs(tables[bad:bad+1],labels,batch,coeff)
        diagonal=costs(tables[bad:bad+1],labels,batch,coeff,diagonal=True)
        for mode,target in enumerate((bad_scores,bad_scores-diagonal)):
            min_target=int(target.min())
            eligible=np.where(target==min_target,scores,100000)
            i,j=np.unravel_index(np.argmin(eligible),eligible.shape)
            record=(min_target,int(scores[i,j]),int(batch[i]),int(j),int(bad_scores[i,j]))
            if mode==0 and (best_target is None or record<best_target):
                best_target=record
            if mode==1 and (best_cross is None or record<best_cross):
                best_cross=record
        repairs+=int((bad_scores==0).sum())
        strict_count+=int((scores<24).sum())
        ties+=int((scores==24).sum())
        for repair in (False,True):
            eligible=np.where(bad_scores==0,scores,100000) if repair else scores
            i,j=np.unravel_index(np.argmin(eligible),eligible.shape)
            value=int(eligible[i,j])
            if value==100000:
                continue
            record=value,int(batch[i]),int(j),int(bad_scores[i,j])
            if repair:
                if best_repair is None or record<best_repair:
                    best_repair=record
            elif best is None or record<best:
                best=record
    report={}
    for name,r in [('best',best),('best_full_repair',best_repair),
                   ('minimum_target_penalty',best_target[1:]),('minimum_target_cross',best_cross[1:])]:
        if r is None:
            report[name]=None
            continue
        energy,t,j,defect=r
        witness=check(labels,t,phases[j],ref)
        assert Fraction(witness['loss'])==Fraction(energy,8*35)
        entry=witness['cut_penalties']['247']
        assert Fraction(entry['cross'])+Fraction(entry['diagonal'])==Fraction(defect,8)
        report[name]=witness
    return dict(displacements=len(masks),phase_choices=len(phases),total_settings=len(masks)*len(phases),
                below_benchmark=strict_count,at_benchmark=ties,full_repairs=repairs,**report)


if __name__=='__main__':
    print(json.dumps(scan(),indent=2))
