"""Plot rows as coordinate lattices and compute their overlaps on the shown cut."""
from itertools import combinations, product
from pathlib import Path
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import numpy as np

OUT=Path(__file__).resolve().parent
DATA=OUT.parents[0]/'oa1024'
from matplotlib import font_manager
import subprocess
font=Path(subprocess.check_output(["fc-match","-f","%{file}","NanumGothic"],text=True))
font_manager.fontManager.addfont(font)
plt.rcParams.update({'font.family':font_manager.FontProperties(fname=font).get_name(),'axes.unicode_minus':False})
ink='#162d39'; teal='#097a78'; blue='#b4cbd0'; gold='#c05726'; grid='#a9bfc3'
qutrit=np.zeros((3,)*4,int)
for x,y in product(range(3),repeat=2):
    qutrit[x,y,(x+y)%3,(x+2*y)%3]=1
bits=np.indices((2,)*6)
phase=sum(bits[j]*bits[(j+1)%5]+bits[j]*bits[5] for j in range(5))
six=1-2*(phase%2)
words=np.load(DATA/'support.npy')
words=words[np.argsort(words[:,:5]@np.array([256,64,16,4,1]))]
target=np.zeros((4,)*8,int)
target[tuple(words.T)]=np.load(DATA/'phase_recombination/quadratic-signs.npy')

def gram(tensor,cut):
    n=tensor.ndim
    order=cut+tuple(i for i in range(n) if i not in cut)
    mat=tensor.transpose(order).reshape(tensor.shape[0]**len(cut),-1)
    return mat@mat.T

controls=[]
for t in (qutrit,six):
    ranks=[]
    for c in combinations(range(1,t.ndim),t.ndim//2-1):
        g=gram(t,(0,)+c)
        assert np.array_equal(g,g[0,0]*np.eye(len(g),dtype=int))
        ranks.append(len(g))
    controls.append(ranks)
data=[gram(qutrit,(0,1)),gram(six,(0,1,2)),gram(target,(0,1,3,6))]
same=[np.flatnonzero(np.abs(g[0])==g[0,0]) for g in data]
assert list(map(len,same))==[1,1,4]
groups=sorted({tuple(np.flatnonzero(row)) for row in abs(data[2])})
assert len(groups)==64 and all(len(b)==4 for b in groups)
order=np.asarray(groups).ravel()
sub=abs(data[2][np.ix_(order[:16],order[:16])])
assert np.array_equal(sub,4*np.kron(np.eye(4,dtype=int),np.ones((4,4),int)))
fig=plt.figure(figsize=(13.5,8.1),facecolor='#f8f7f2')
fig.text(.05,.944,'절반의 좌표가 서로 구별되는가?',fontsize=28,color=ink,weight='bold')
fig.text(.052,.895,'한쪽 좌표마다 반대편의 상태벡터가 하나씩 정해진다. 최대 얽힘이면 이 벡터들이 모두 직교한다.',fontsize=13,color=ink)
cols=[(.052,.25),(.337,.25),(.625,.335)]
titles=['2차원  ·  AME(4,3)','3차원  ·  AME(6,2)','4차원  ·  AME(8,4)?']
descs=['두 좌표, 각 3가지 값','세 좌표, 각 2가지 값','검산 후보의 4×4×4 격자를 네 단면으로 펼침']
def proj(p):
    arr=np.asarray(p)
    return arr[:2]+(arr[2]*np.array([.42,.34]) if len(arr)>2 else 0)
def lattice(ax,coords,selected,shift=(0,0),size=26):
    coords=list(coords); index=set(coords)
    for i,p in enumerate(coords):
        for k in range(len(p)):
            q=list(p); q[k]+=1
            if tuple(q) in index:
                xy=np.stack([proj(p),proj(q)])+shift
                ax.plot(*xy.T,color=grid,alpha=.55,zorder=1,lw=.65)
        x,y=proj(p)+shift
        ax.scatter(x,y,s=size*(1.8 if i in selected else 1),
                   c=gold if i in selected else blue,zorder=4 if i in selected else 2,
                   edgecolors='#ffffff',linewidth=.4)
for i,(left,w) in enumerate(cols):
    fig.text(left,.805,titles[i],fontsize=19,color=teal,weight='bold')
    fig.text(left,.759,descs[i],fontsize=11,color=ink)
    a=fig.add_axes([left,.47,w,.255])
    a.set_aspect('equal');a.axis('off')
    if i<2:
        base=3-i
        lattice(a,product(range(base),repeat=i+2),set(same[i]),size=115)
        a.margins(.18)
    else:
        coords=list(product(range(4),repeat=4))
        for j in range(4):
            shift=((j%2)*5.5,(1-j//2)*5.3)
            small=list(product(range(4),repeat=3))
            selected={k for k,p in enumerate(small) if coords.index(p+(j,)) in same[i]}
            lattice(a,small,selected,shift=shift,size=9)
            a.text(shift[0]+2,shift[1]-.55,f'네 번째 값 {j}',ha='center',fontsize=8,color=ink)
        a.margins(.09)
    mat=abs(data[i]) if i<2 else sub
    b=fig.add_axes([left+.02,.171,w*.76,.235])
    b.imshow(mat/mat.max(),cmap=ListedColormap(['#e1eae7',teal if i<2 else gold]),vmin=0,vmax=1,
             interpolation='nearest'); b.set_xticks([]); b.set_yticks([])
    for sp in b.spines.values():sp.set_visible(False)
    labels=['9개 행 모두 직교  ·  3/3 분할','8개 행 모두 직교  ·  10/10 분할','4개씩 같은 방향  ·  34/35 분할']
    fig.text(left,.115,labels[i],fontsize=12,color=ink,weight='bold')
fig.text(.052,.045,'격자의 주황색은 기준 행과 같은 방향(부호 포함)의 행. 아래는 행 사이 내적의 절댓값. 오른쪽은 1247 | 3568 분할을 묶음별로 정렬한 뒤 256행 중 첫 16행·열을 표시.',fontsize=10,color=ink)
fig.savefig(OUT/'coordinate-geometry.png',dpi=160,facecolor=fig.get_facecolor())
print(json.dumps(dict(control_ranks=controls, highlighted_target_rows=same[2].tolist(),
                    coordinates=[list(np.unravel_index(int(i),(4,)*4)) for i in same[2]]),
                 default=int,indent=2))
