"""Plot exact cut tests and eigenvalue multiplicities from three state vectors."""
from itertools import combinations, product
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Rectangle
import numpy as np


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "research/ame84" if (ROOT / "research/ame84").is_dir() else ROOT
INK, TEAL, AMBER, MUTED = "#173244", "#007b74", "#b34519", "#546777"
PAPER, GRID = "#fbfaf6", "#d6dfdd"


def spectra(state, n, d):
    dimension = d**(n//2)
    norm = int(np.square(state).sum())
    cuts = [(0,) + subset for subset in combinations(range(1,n),n//2-1)]
    eigenvalues = []
    for subset in cuts:
        perm = subset + tuple(i for i in range(n) if i not in subset)
        mat = np.ascontiguousarray(state.transpose(perm).reshape(dimension,dimension))
        gram = mat @ mat.T
        if np.array_equal(dimension*gram,norm*np.eye(dimension,dtype=np.int64)):
            rank = dimension
        else:
            pnum = int(np.square(gram).sum())
            assert pnum % norm == 0
            scale = pnum // norm
            assert np.array_equal(gram @ gram,scale*gram) and norm % scale == 0
            rank = norm // scale
        eigenvalues.append(np.r_[np.full(rank,1/rank),np.zeros(dimension-rank)])
    return np.array(eigenvalues)


def available_font():
    fonts = {f.name for f in font_manager.fontManager.ttflist}
    return next((name for name in ("NanumGothic","Noto Sans CJK KR","Noto Sans CJK JP",
                                    "AppleGothic","Malgun Gothic") if name in fonts), "DejaVu Sans")


def main():
    qutrit = np.zeros((3,)*4,dtype=np.int64)
    for a,b in product(range(3),repeat=2):
        qutrit[a,b,(a+b)%3,(a+2*b)%3] = 1
    qubit = np.empty((2,)*6,dtype=np.int64)
    edges = [(i,(i+1)%5) for i in range(5)] + [(i,5) for i in range(5)]
    for x in product(range(2),repeat=6):
        qubit[x] = (-1)**sum(x[a]*x[b] for a,b in edges)
    graph = np.load(DATA / "oa1024/phase_recombination/graph-signs.npy").astype(np.int64)
    states = [(4,3,qutrit), (6,2,qubit), (8,4,graph.reshape((4,)*8))]
    fig = plt.figure(figsize=(12,6.4), facecolor=PAPER)
    plt.rcParams.update({"font.family":available_font(),"axes.unicode_minus":False})
    fig.text(.055,.925,"반으로 나누면 보이는 얽힘의 모양",fontsize=24,weight="bold",color=INK)
    fig.text(.057,.862,"위쪽의 한 칸은 균형 분할 하나, 아래쪽의 높이는 축약 상태 고유값이 목표의 몇 배인지 나타낸다.",
             fontsize=12,color=MUTED)
    labels = ["AME(4,3)","AME(6,2)","AME(8,4) 후보"]
    details = ["고유값 9개가 모두 1/9","고유값 8개가 모두 1/8","결함 분할에서 64개는 1/64, 192개는 0"]
    for index,(n,d,state) in enumerate(states):
        left=.057+index*.314
        shape=spectra(state,n,d)
        count,dim=shape.shape
        good=np.all(shape == np.full(dim,1/dim), axis=1)
        fig.text(left,.755,labels[index],fontsize=16,weight="bold",color=INK)
        fig.text(left,.700,f"{n//2} | {n//2} 분할   ·   {good.sum()} / {count}개 통과",fontsize=12,color=MUTED)
        strip=fig.add_axes([left,.635,.267,.034],facecolor=PAPER)
        for k, ok in enumerate(good):
            strip.add_patch(Rectangle((k,0),1,1,color=TEAL if ok else AMBER,ec=PAPER,lw=.8))
        strip.set(xlim=(0,count),ylim=(0,1));strip.axis("off")
        ax=fig.add_axes([left,.272,.267,.27],facecolor=PAPER)
        for side in ("top","right","left"):ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_color(GRID)
        ax.set_ylim(-.15,4.5);ax.set_xlim(0,1)
        ax.set_yticks([0,1,4],["0","1","4"])
        ax.set_xticks([0,.25,1],["0","25%","100%"] if index==2 else ["0","","100%"])
        ax.tick_params(length=0,colors=MUTED,labelsize=9,pad=4)
        ax.grid(axis="y",color=GRID,lw=.6,zorder=0)
        e=shape[0] if np.all(good) else shape[~good][0]
        edges=np.linspace(0,1,dim+1)
        color=AMBER if index==2 else TEAL
        ax.stairs(dim*e,edges,fill=True,baseline=0,color=color,alpha=.15)
        ax.stairs(dim*e,edges,baseline=None,color=color,lw=2.4)
        if index==2:
            ax.axhline(1,ls=(0,(4,3)),color=TEAL,lw=1.7)
            ax.text(.51,1.32,"35개 분할의 목표",color=TEAL,fontsize=9)
        else:
            for x in edges[1:-1]:ax.vlines(x,0,1,color=PAPER,lw=1.1)
        fig.text(left,.172,details[index],fontsize=11,color=color,weight="bold")
    fig.text(.057,.078,"가로축  큰 값부터 정렬한 고유값의 누적 개수 비율        세로축  고유값 × 한쪽 공간의 차원",fontsize=10,color=MUTED)
    fig.savefig(Path(__file__).with_name("ame-spectra.png"),dpi=170,facecolor=PAPER)
    plt.close(fig)


if __name__ == "__main__":
    main()
