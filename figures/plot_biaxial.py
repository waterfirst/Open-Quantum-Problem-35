"""Draw the biaxial nematic schematic and the measured AME marginal trade-off."""
import json
from fractions import Fraction
from itertools import product
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import FancyArrowPatch, Polygon
import numpy as np


FIGURES = Path(__file__).resolve().parent
DATA = FIGURES.parent / "research" / "ame84"
INK, SLATE = "#193c41", "#506665"
GREEN, GOLD, PURPLE = "#087c71", "#ae6925", "#645381"
RUST, PAPER, GRID = "#a3432b", "#fcfaf5", "#d6dfd9"


def score_points():
    graph = json.loads((DATA / "oa1024/phase_recombination/direct-marginals.json").read_text())
    penalties = {
        tuple(r["cut"]): 256 * Fraction(r["purity_numerator"], r["purity_denominator"]) - 1
        for r in graph if 1 in r["cut"]
    }
    target = (1, 2, 4, 7)
    baseline = penalties[target], sum(penalties.values()) - penalties[target]
    tie = json.loads((DATA / "dirac/tie.json").read_text())
    scores = {k: Fraction(v) for k, v in tie["cut_scores"].items()}
    tied = scores["1247"], sum(scores.values()) - scores["1247"]

    data = json.loads((DATA / "biaxial-gates.json").read_text())
    def point(row):
        bad = Fraction(row["bad_penalty"])
        return bad, 35 * Fraction(row["loss"]) - bad
    observations = [point(row) for row in data["observations"]]
    example = next(r for r in data["observations"] if (r["order"],r["t1"],r["t2"]) == (0,"-1","-1"))
    assert len(penalties) == len(scores) == 35 and len(observations) == 50
    assert baseline == (3, 0) and tied == (0, 3) and point(example) == (1, 10)
    assert all(x + y >= 3 for x, y in observations)
    return baseline, tied, point(example), sorted(set(observations)), data["sites_1_based"]


def draw_directors(ax):
    # Orthographic projection of orthogonal material axes, with depth-sorted faces.
    view = np.array([.49, -.66, .57])
    view /= np.linalg.norm(view)
    right = np.cross([0, 0, 1], view)
    right /= np.linalg.norm(right)
    projection = np.array([right, np.cross(view, right)])
    sizes = np.array([1.03, .49, .23])

    def board(cx, cy, scale, turn=0, alpha=1):
        c, s = np.cos(turn), np.sin(turn)
        rotation = np.array([[c,-s,0],[s,c,0],[0,0,1]])
        faces = []
        for k, sign in product(range(3), (-1, 1)):
            basis = np.eye(3)
            normal = rotation @ (sign*basis[k])
            if normal @ view <= 0:
                continue
            corners = []
            for u, v in ((-1,-1),(1,-1),(1,1),(-1,1)):
                p = sign*basis[k] + u*basis[(k+1)%3] + v*basis[(k+2)%3]
                corners.append(projection @ rotation @ (p*sizes))
            faces.append((normal @ view, k, scale*np.asarray(corners) + [cx,cy]))
        for _, k, corners in sorted(faces,key=lambda part:part[0]):
            ax.add_patch(Polygon(corners, facecolor=["#b0c7bc","#9eb5b0","#dce8d9"][k],
                                 edgecolor="#64827b", linewidth=.85, alpha=alpha))

    center=np.array([1.52,1.05])
    board(*center, .84)
    for i, (name, length, color, offset) in enumerate([
        ("n",1.70,GREEN,(.04,-.06)), ("m",1.58,GOLD,(.03,.08)), ("ℓ",1.03,PURPLE,(.01,.11))
    ]):
        vec = projection[:,i] * length
        ax.add_patch(FancyArrowPatch(center-vec,center+vec,arrowstyle="<|-|>",
                                      mutation_scale=10,color=color,lw=1.55))
        ax.text(*(center+vec+offset),name,ha="center",va="center",color=color,
                fontsize=15,fontfamily="DejaVu Sans",fontstyle="italic",weight="bold")
    for cx, cy, scale, angle in ((3.36,1.73,.34,.06),(4.04,1.30,.36,-.11),
                                 (3.20,.95,.32,-.06),(3.82,.48,.36,.10)):
        board(cx,cy,scale,angle,.88)
    ax.set(xlim=(-.2,4.48),ylim=(-.20,2.30),aspect="equal")
    ax.axis("off")


def draw_gates(ax, pairs):
    sides = [(1,2,4,7), (3,5,6,8)]
    xs = np.array([.7,1.48,2.26,3.04])
    pos = {j:(xs[k],1-row) for row,side in enumerate(sides) for k,j in enumerate(side)}
    for j in (0,1):
        ax.plot([.45,3.28],[j,j],color=GRID,lw=2,zorder=0)
    for group,color,name,offset in zip(pairs,(GREEN,PURPLE),("P","Q"),(-.14,.13)):
        a,b = [np.array(pos[j]) for j in group]
        ax.plot([a[0],b[0]],[a[1],b[1]],color=color,lw=2.3)
        midpoint=(a+b)/2+[offset,0]
        ax.text(*midpoint,name,va="center",ha="center",color=color,weight="bold",fontsize=12)
    for j,(x,y) in pos.items():
        ax.scatter(x,y,s=203,color=PAPER,edgecolor=INK,linewidth=1.1,zorder=4)
        ax.text(x,y,str(j),va="center",ha="center",fontsize=10,color=INK,zorder=5)
    ax.text(.2,1,"A",ha="right",va="center",weight="bold",color=SLATE)
    ax.text(.2,0,"Aᶜ",ha="right",va="center",weight="bold",color=SLATE,fontfamily="DejaVu Sans")
    ax.set(xlim=(-.15,3.65),ylim=(-.28,1.28))
    ax.axis("off")


def main(english=False):
    translations = {
        "이축 네마틱 액정과 AME(8,4)의 두 결합": "Biaxial nematic order and two gates on AME(8,4)",
        "1247 분할에서 줄인 오차가 나머지 34개에서 얼마나 늘어나는지 추적했다.": "A reduction on cut 1247 can raise the total error on the other 34 cuts.",
        "액정의 세 직교 주축": "Three orthogonal directors",
        "판 모양 입자의 길이·폭·두께 방향이 함께 정렬된다.\n양쪽 화살촉은 축의 두 끝이 동등하다는 뜻이다.": "The boards align along their length, width and thickness.\nThe two ends of each director are equivalent.",
        "분할을 가로지르는 두 결합": "Two gates crossing the cut",
        "P는 1·5번, Q는 2·5번 입자를 잇는다.\n이 예의 두 연산자는 입자 5에서 반교환한다.": "P acts on sites 1 and 5, Q on sites 2 and 5.\nThe operators anticommute at site 5.",
        "35개 분할의 손실을 합치면": "Adding up all 35 cut penalties",
        "원래 후보  (3, 0)": "Original  (3, 0)",
        "디랙 동률  (0, 3)": "Dirac tie  (0, 3)",
        "두 결합의 한 예  (1, 10)": "Two-gate example  (1, 10)",
        "회색 점은 두 결합의 각도·순서 50가지에서 얻은 좌표다.\n점수가 같은 설정은 겹친다. 점선 위는 L = 3/35다.": "Grey points show 50 angle and order settings.\nEqual scores overlap. The dashed line is L = 3/35.",
    }
    def label(s):
        return translations[s] if english else s
    available = {f.name for f in font_manager.fontManager.ttflist}
    plt.rcParams.update({"font.family":next((name for name in ("NanumGothic","Noto Sans CJK KR",
                          "Noto Sans CJK JP") if name in available),"sans-serif"),
                         "axes.unicode_minus":False,"text.color":INK,"axes.labelcolor":INK})
    baseline,tied,example,points,pairs = score_points()
    fig = plt.figure(figsize=(10.8,6.5),facecolor=PAPER)
    def text(x,y,s,size=11,color=INK,bold=False):
        fig.text(x,y,label(s),va="top",fontsize=size,color=color,weight="bold" if bold else "normal")

    text(.05,.951,"이축 네마틱 액정과 AME(8,4)의 두 결합",23,bold=True)
    text(.051,.865,"1247 분할에서 줄인 오차가 나머지 34개에서 얼마나 늘어나는지 추적했다.",12,SLATE)
    text(.05,.755,"액정의 세 직교 주축",15,bold=True)
    draw_directors(fig.add_axes([.048,.507,.368,.202]))
    text(.05,.497,"판 모양 입자의 길이·폭·두께 방향이 함께 정렬된다.\n양쪽 화살촉은 축의 두 끝이 동등하다는 뜻이다.",10.5,SLATE)
    text(.05,.365,"분할을 가로지르는 두 결합",15,bold=True)
    draw_gates(fig.add_axes([.055,.175,.338,.125]),pairs)
    text(.05,.137,"P는 1·5번, Q는 2·5번 입자를 잇는다.\n이 예의 두 연산자는 입자 5에서 반교환한다.",10.5,SLATE)

    text(.505,.755,"35개 분할의 손실을 합치면",15,bold=True)
    ax = fig.add_axes([.565,.247,.365,.438],facecolor=PAPER)
    ax.fill([0,3,0],[0,0,3],color="#d6eade",zorder=0)
    ax.plot([0,3],[3,0],ls="--",lw=1.4,color=GREEN)
    xs,ys=zip(*points)
    ax.scatter(xs,ys,s=35,facecolor="#9aa8a2",edgecolor=PAPER,zorder=3,linewidth=.8)
    for (x,y),mark,color,desc,offset in [
        (baseline,"o",INK,"원래 후보  (3, 0)",(-19,14)),
        (tied,"D",GREEN,"디랙 동률  (0, 3)",(8,8)),
        (example,"s",RUST,"두 결합의 한 예  (1, 10)",(9,-2))
    ]:
        ax.scatter(float(x),float(y),s=60,marker=mark,color=color,edgecolor=PAPER,zorder=5)
        ax.annotate(label(desc),(float(x),float(y)),xytext=offset,textcoords="offset points",
                    fontsize=9.2,color=color,weight="bold",ha="right" if x==3 else "left")
    ax.text(.60,.52,"L < 3/35",fontsize=10,color=GREEN,weight="bold")
    ax.set(xlim=(-.13,3.32),ylim=(-.48,13.15),xticks=[0,1,2,3],yticks=[0,3,6,9,12],
           xlabel="Cut 1247 penalty" if english else "1247 분할의 점수",
           ylabel="Sum over the other 34 cuts" if english else "나머지 34개 점수의 합")
    ax.set_axisbelow(True)
    ax.grid(axis="y",color=GRID,lw=.6)
    ax.spines[["top","right"]].set_visible(False)
    for spine in ("left","bottom"):
        ax.spines[spine].set_color("#9daea7")
    ax.tick_params(length=3,color="#9daea7",labelcolor=SLATE)
    text(.505,.137,"회색 점은 두 결합의 각도·순서 50가지에서 얻은 좌표다.\n점수가 같은 설정은 겹친다. 점선 위는 L = 3/35다.",10,SLATE)
    filename = "biaxial-nematic-ame-en.png" if english else "biaxial-nematic-ame.png"
    fig.savefig(FIGURES/filename,dpi=175,facecolor=PAPER)
    plt.close(fig)


if __name__ == "__main__":
    main()
    main(english=True)
