"""Linear conditions on a Boolean phase from row and column pair orthogonality."""
from geometry import kernels,cuts
import itertools, json
from pathlib import Path
basis={}
def residue(w):
    for bit in sorted(basis,reverse=True):
        if (w>>bit)&1:w^=basis[bit]
    return w
def insert(w):
    while w and w.bit_length()-1 in basis:w^=basis[w.bit_length()-1]
    if w:basis[w.bit_length()-1]=w

pairs=[]
for i,a in enumerate(cuts):
    if 0 not in a:continue
    v=tuple(map(int,kernels[i]))
    w=tuple(map(int,kernels[cuts.index(tuple(j for j in range(8) if j not in a))]))
    pairs.append((v,w))
    for small,large in ((v,w),(w,v)):
        for u in small[1:3]:
            cube=sorted(set(large)|{t^u for t in large})
            for x in range(1024):
                if all(x<=(x^t) for t in cube):
                    insert(sum(1<<(x^t) for t in cube))
rank=len(basis)
mixed=[residue((1<<0)^(1<<u)^(1<<t)^(1<<(u^t))) for v,w in pairs for u in v[1:3] for t in w[1:3]]
for row in mixed:insert(row)
print('sign parity rank',rank,'phase dimension',1024-rank,'mixed image rank',len(basis)-rank)
