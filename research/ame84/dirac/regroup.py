"""Search paired-binary matrix constructions away from the original graph."""
from collections import Counter
from pathlib import Path
import json
import subprocess
import sys
import numpy as np
from dirac_search import HERE, ROWS, PARITY, LABELS, direct


def graphs():
    rng=np.random.default_rng(841604)
    yield "original", ROWS
    # All simple circulant graphs of order 16, with arbitrary new pairings.
    for v in range(256):
        yield "circulant", [sum(1<<j for j in range(16) if j!=i and
                              v&(1<<(min((i-j)%16,(j-i)%16)-1))) for i in range(16)]
    # Graph of quadratic residues modulo 17, also extended by one connected vertex.
    squares={t*t%17 for t in range(1,17)}
    for extended in (False, True):
        size=17+int(extended)
        g=[sum(1<<j for j in range(size) if i!=j and
               (i==17 or j==17 or (i-j)%17 in squares)) for i in range(size)]
        def reduce(cur):
            if len(cur)==16:
                yield "residue/measurement",cur
                return
            for k in (0,len(cur)-1):
                neighbors=[j for j,row in enumerate(cur) if row>>k&1]
                for kind in ("Z","Y","X"):
                    new=cur.copy()
                    pivot=neighbors[0]
                    for t in ([] if kind=="Z" else [k] if kind=="Y" else [pivot,k,pivot]):
                        ns=new[t]
                        for j in range(len(new)):
                            if ns>>j&1: new[j]^=ns^(1<<j)
                    yield from reduce([((r>>(k+1))<<k)|(r% (1<<k)) for j,r in enumerate(new) if j!=k])
        yield from reduce(g)
    # Nonlocal perturbations, including products of two independent rank-two updates.
    for run in range(384):
        g=ROWS.copy()
        if run%3==0:
            for _ in range(2+run%7):
                i,j=rng.choice(16,2,replace=False)
                g[i]^=1<<int(j); g[j]^=1<<int(i)
        else:
            for _ in range(2+run%3):
                a,b=map(int,rng.integers(1,65536,2))
                for i in range(16):
                    g[i]^=(b if a>>i&1 else 0)^(a if b>>i&1 else 0)
        yield "graph perturbation",g


def main(binary):
    pool={tuple(map(int,g)):family for family,g in graphs()}
    contents="".join(" ".join(map(str,g))+"\n" for g in pool)
    output=subprocess.run([binary],input=contents,text=True,check=True,capture_output=True)
    records=[list(map(int,line.split())) for line in output.stdout.splitlines()]
    assert len(records)==len(pool)
    hist=np.sum([row[:4] for row in records],axis=0)
    lowest=int(np.flatnonzero(hist)[0])
    match=next(i for i,row in enumerate(records) if row[lowest])
    g=list(pool)[match]
    pairs=records[match][4+8*lowest:12+8*lowest]
    axes=[15-k for p in pairs for k in range(16) if p>>k&1]
    signs=np.ones(65536,np.int32)
    for i,row in enumerate(g):
        signs*=1-2*((LABELS>>i)&1)*PARITY[LABELS & (row%(1<<i))]
    signs=signs.reshape((2,)*16).transpose(axes).reshape(-1)
    scores=direct(signs,np.zeros_like(signs))
    assert sum(scores)==lowest
    print(json.dumps(dict(distinct_graphs=len(pool),families=Counter(pool.values()),
        groupings_per_graph=2027025,groupings_covered=len(pool)*2027025,
        histogram_35L_0_to_3=hist.tolist(),lowest_numerator=lowest,
        witness_rows=g,pair_masks=pairs,cut_scores=[str(s) for s in scores]),indent=2))
if __name__=="__main__":main(str(Path(sys.argv[1]).resolve()))
