import numpy as np,itertools,json
from pathlib import Path
root=Path(__file__).parent
M=np.array([[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]],dtype=np.int32)
H=np.array([(1,0,0),(1,1,1),(1,2,3),(1,3,2),(0,1,0),(0,0,1),(0,1,1),(1,0,2)],dtype=np.int32).T
messages=np.array(list(itertools.product(range(4),repeat=3)),dtype=np.int32)
words=np.bitwise_xor.reduce(M[messages[:,:,None],H[None,:,:]],axis=1)
assert len(np.unique(words,axis=0))==64
md=int(np.count_nonzero(words[1:],axis=1).min());assert md==5
allv=np.indices((4,)*8,dtype=np.int32).reshape(8,-1).T
syndrome=np.bitwise_xor.reduce(M[H[None,:,:],allv[:,None,:]],axis=2)
C=allv[np.all(syndrome==0,axis=1)];assert C.shape==(1024,8)
np.save(root/'support.npy',C)
weights=np.array([64,16,4,1]);cuts=[]
for A in itertools.combinations(range(8),4):
 ia=C[:,A]@weights;count=np.bincount(ia,minlength=256)
 assert np.all(count==4)
 if 0 not in A:continue
 B=tuple(i for i in range(8) if i not in A);ib=C[:,B]@weights
 mat=np.zeros((256,256),dtype=np.int32);mat[ia,ib]=1
 assert mat.sum()==1024 and np.all(mat.sum(axis=0)==4)
 # Group identical row supports. Every component must be a complete 4x4 bipartite block.
 groups={}
 for i in range(256):groups.setdefault(tuple(np.flatnonzero(mat[i])),[]).append(i)
 assert len(groups)==64 and all(len(rows)==4 and len(cols)==4 for cols,rows in groups.items())
 assert len(set(j for cols in groups for j in cols))==256
 rho=mat@mat.T
 numerator=int(np.sum(rho.astype(np.int64)**2))
 assert numerator==1024**2//64
 cuts.append(dict(A=[i+1 for i in A],B=[i+1 for i in B],blocks=64,block_size=4,uniform_phase_purity='1/64'))
 # Store point indices of each small 4x4 phase block for subsequent optimizers.
 blocks=[]
 idx=np.full((256,256),-1,dtype=np.int32);idx[ia,ib]=np.arange(1024)
 for cols,rows in groups.items():blocks.append(idx[np.ix_(rows,cols)].tolist())
 cuts[-1]['phase_blocks']=blocks
out=dict(H=H.tolist(),dual_code_dimension=3,dual_code_minimum_distance=md,support_size=len(C),all_70_four_party_projections_have_each_word_four_times=True,balanced_cuts=35,blocks_per_cut=64,uniform_amplitude='1/32',uniform_phase_schmidt_rank=64,uniform_phase_loss=3,cuts=cuts,solved=False)
(root/'result.json').write_text(json.dumps(out,indent=2))
print({k:v for k,v in out.items() if k not in ('cuts','H')})
