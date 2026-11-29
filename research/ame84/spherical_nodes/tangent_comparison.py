"""Compare matrix-valued differentials for the previously flat cuts of both witnesses."""
from itertools import combinations
import json
import numpy as np
from test_tetra import OUT,CUTS,load_support,triple_features

def analyze(g):
    ids=np.arange(65536)
    par=np.array([int(i).bit_count()%2 for i in ids],dtype=np.uint8)
    edges=np.zeros(16,int)
    expected=np.full(len(ids),int(g[0]<0))
    for i in range(16):
        expected^=((ids>>i)&1)*int(g[1<<i]!=g[0])
        for j in range(i):
            if g[0]*g[1<<i]*g[1<<j]*g[(1<<i)^(1<<j)]<0:
                edges[i]|=1<<j; edges[j]|=1<<i
                expected^=((ids>>i)&(ids>>j)&1)
    assert np.array_equal(1-2*expected,g)
    gamma=np.zeros_like(ids)
    for i,ei in enumerate(edges): gamma^=((ids>>i)&1)*ei
    counts=np.zeros((2,65536),np.int16)
    bad=[]
    for cut in CUTS:
        ax=[b for i in cut for b in (14-2*i,15-2*i)]
        am=sum(1<<i for i in ax); bm=65535^am
        xvals=np.array([sum(((x>>j)&1)<<p for j,p in enumerate(ax)) for x in range(256)])
        keys=gamma[xvals]&bm
        if len(np.unique(keys))!=256:
            bad.append(''.join(str(i+1) for i in cut));continue
        inverse=np.zeros_like(ids);inverse[keys]=xvals
        xx=inverse[ids&bm]; zz=ids^gamma[xx]
        assert np.all((zz&bm)==0)
        p=par[xx&zz]
        counts[0]+=p==0; counts[1]+=p==1
    ker=set((int(a),int(i+1)) for a,i in np.argwhere(counts[:,1:]==0))
    orbit={(1-int(par[x&z]),int((z<<(2*i))^gamma[x<<(2*i)])) for i in range(8)
           for x in range(4) for z in range(4) if x or z}
    hist=dict(zip(*np.unique(counts[:,1:],return_counts=True)))
    return dict(projective_kernel=len(ker),projective_rank=131070-len(ker),
                matches_LU=ker==orbit,failed_cuts=bad,
                smallest_positive_eigenvalue_times_64=int(min(k for k in hist if k>0)),
                spectrum_of_64JtJ={int(k):int(v) for k,v in hist.items()})
if __name__=='__main__':
    data=json.loads((OUT/'results.json').read_text())['chiral']['best_exact_repair']
    w,s,_,_=load_support();triples,D=triple_features(w)
    g=np.load(OUT.parents[0]/'oa1024/phase_recombination/graph-signs.npy').astype(np.int64)
    design=D[triples.index(tuple(x-1 for x in data['triple']))]
    new=g*np.where(design[np.arange(65536)>>6]==0,1,-1)
    a,b=analyze(g),analyze(new)
    assert a['projective_kernel']==120 and a['failed_cuts']==['1247']
    assert set(b['failed_cuts'])=={c for c,q in data['scores'].items() if q!='0'}
    print(json.dumps(dict(original=a,repaired=b),indent=2))
