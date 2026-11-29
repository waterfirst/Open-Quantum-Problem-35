"""Enumerate all coherent sign flips in the graph basis of the exact candidate."""
from geometry import words,columns,cuts
import sys,json
from pathlib import Path
import numpy as np
from itertools import combinations
out=Path(sys.argv[2])
signs=np.load(out/'quadratic-signs.npy')
# Local binary Fourier transforms on the six dependent bits give the state
# (-1)^(Q(x)+y.Lx)/256, with x the ten systematic coordinates.
free=tuple(columns)
dep=tuple(j for j in range(8) if j not in free)
def graph_sign(w):
    digit=np.array([(w>>(2*(7-j)))&3 for j in range(8)])
    x=int(digit[list(free)]@np.array([256,64,16,4,1]))
    phase=sum(int(a&b).bit_count() for a,b in zip(digit[list(dep)],words[x,list(dep)]))
    return int(signs[x])*(-1)**phase
G=np.zeros((16,16),dtype=int)
for i,j in combinations(range(16),2):
    G[i,j]=G[j,i]=int(graph_sign(0)*graph_sign(1<<i)*graph_sign(1<<j)*graph_sign((1<<i)^(1<<j))<0)
par=np.array([x.bit_count()%2 for x in range(65536)])
pools=np.arange(65536); byte=np.arange(256)
pen=np.zeros((2,65536),int)
all_pen=[]
for A in cuts:
    if 0 not in A:continue
    ax=[2*(7-i)+j for i in A for j in (0,1)]
    bx=[i for i in range(16) if i not in ax]
    def pack(bits):
        return sum(((pools>>i)&1)<<j for j,i in enumerate(bits))
    u,v=pack(ax),pack(bx)
    # y=M.T x, represented as a byte.
    image=np.array([sum((sum(((x>>i)&1)*G[a,b] for i,a in enumerate(ax))%2)<<j for j,b in enumerate(bx)) for x in byte])
    kernel=byte[image==0];defect=len(kernel).bit_length()-1
    pick=np.full(256,-1,int);pick[image]=byte
    u_out=np.any(par[byte[:,None]&kernel]!=0,axis=1)[u]
    v_in=pick[v]>=0
    parity=par[np.maximum(pick[v],0)&u]
    stages=[]
    for j in (0,1):
        extra=v_in & (u_out | (parity==j))
        rank_defect=defect-u_out.astype(int)+extra.astype(int)
        cost=(1<<rank_defect)-1
        pen[j]+=cost
        stages.append(cost)
    all_pen.append(stages)
valid=pen[:,1:]
val=int(valid.min()); j,t=np.argwhere(valid==val)[0];t=int(t)+1;j=int(j)
# j=0 is a real parity projection; j=1 is the relative-i branch (rank-one update).
base=np.array([graph_sign(x) for x in pools],np.int32)
np.save(out/'graph-signs.npy',base)
np.save(out/'axis-costs.npy',np.asarray(all_pen,dtype=np.uint8))
branch=1-2*par[pools&t]
if j==0:
    re=base*((1+branch)//2); im=np.zeros_like(re)
else:
    re=base;im=base*branch
norm=int(re@re+im@im); exact=[]
for A in cuts:
    if 0 not in A:continue
    order=A+tuple(i for i in range(8) if i not in A)
    def mat(v):return v.reshape((4,)*8).transpose(order).reshape(256,256)
    R,I=mat(re),mat(im)
    rr=R@R.T+I@I.T;ri=I@R.T-R@I.T
    weight=int(np.sum(rr.astype('int64')**2+ri.astype('int64')**2))*256
    assert weight%norm**2==0
    exact.append(weight//norm**2-1)
assert sum(exact)==val and np.array_equal(exact,np.array(all_pen)[:,j,t])
np.savez_compressed(out/'best-recombination.npz',real=re,imag=im,norm_sq=norm)
report=dict(branches=int(valid.size),minimum_loss_numerator=val,denominator=35,
            masks_at_minimum=int(np.sum(valid==val)),j=j,mask=t,all_cut_penalties=exact,
            hist={str(k):int((valid==k).sum()) for k in np.unique(valid)})
print({k:v for k,v in report.items() if k!='hist'})
json.dump(report,open(out/'interferometer.json','w'),indent=2)
