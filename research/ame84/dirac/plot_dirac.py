"""Show the doubled matrix spectrum and all 35 verified cut scores."""
from fractions import Fraction
from pathlib import Path
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np

HERE = Path(__file__).resolve().parent
source = json.loads((HERE / "tie.json").read_text())
first = json.loads((HERE / "result.json").read_text())
records = json.loads((HERE.parent / "oa1024/phase_recombination/direct-marginals.json").read_text())
before = {"".join(map(str, row["cut"])): 256*Fraction(row["purity_numerator"],row["purity_denominator"])-1
          for row in records if 1 in row["cut"]}
after = {cut: Fraction(value) for cut,value in source["cut_scores"].items()}
cuts = sorted(before)
assert len(cuts) == 35 and after.keys() == before.keys()
assert sum(after.values())/35 == Fraction(source["loss"])
assert before["1247"] == 3 and after["1247"] == 0 and source["target_rank"] == 256

fonts = {f.name for f in font_manager.fontManager.ttflist}
plt.rcParams.update({"font.family": next((f for f in ["NanumGothic","Noto Sans CJK KR","Noto Sans CJK JP"]
                                         if f in fonts), "sans-serif"), "axes.unicode_minus":False})
ink, teal, rust, muted, bg = "#183b40", "#077a73", "#a34226", "#4a6264", "#fcfaf5"
fig = plt.figure(figsize=(10, 5.7), facecolor=bg)
def label(x, y, text, size, color=ink, bold=False):
    fig.text(x, y, text, va="top", fontsize=size, color=color, weight="bold" if bold else "normal")

label(.055,.94,"1247을 복구하고도 전체 손실 3/35를 유지했다",21,bold=True)
label(.055,.846,"네 디랙 행렬의 간섭항이 겹치게 바꾸자 남은 결함이 1247에서 1456으로 옮겨갔다.",12,muted)
label(.055,.711,"1247 분할의 디랙 행렬 고유값",14,bold=True)
label(.507,.711,"같은 상태의 35개 분할 점수",14,bold=True)
ax = fig.add_axes([.10,.329,.322,.27],facecolor=bg)
x = np.arange(-2,3)
r = source["target_rank"]
original_rank = 64
ax.bar(x-.14,[original_rank,0,512-2*original_rank,0,original_rank],.28,color=rust,label="원래")
ax.bar(x+.14,[0,r,0,r,0],.28,color=teal,label="네 행렬을 섞은 후")
ax.set(xticks=x,yticks=[0,128,256,384],ylim=(0,415))
ax.set_xlabel("고유값")
ax.legend(frameon=False,loc="lower center",bbox_to_anchor=(.52,1.0),ncol=2,fontsize=8.5,handlelength=1.15)
ax.text(-.15,1.03,"개수",transform=ax.transAxes,fontsize=9,color=muted)
bx = fig.add_axes([.545,.329,.377,.27],facecolor=bg)
t=np.arange(1,36)
bx.bar(t,[float(Fraction(first["scores"][c])) for c in cuts],width=.48,color="#c6d5d0")
bx.bar(t,[float(after[c]) for c in cuts],width=.73,color=teal)
m=cuts.index("1456")
bx.annotate("1456", (m+1,3), xytext=(-32,0),textcoords="offset points",fontsize=9,va="center",color=teal)
j=cuts.index("1247")
bx.scatter(j+1,float(before["1247"]),marker="D",s=32,color=rust,zorder=4,label="원래 1247")
bx.scatter(j+1,0,s=36,facecolor=bg,edgecolor=teal,zorder=4)
bx.annotate("1247", (j+1,3), xytext=(6,0),textcoords="offset points",fontsize=9,va="center",color=rust)
bx.set(xlim=(.1,35.9),ylim=(-.09,3.32),yticks=[0,1,2,3],xticks=[1,10,20,30,35])
bx.set_xlabel("분할 번호 (한쪽 입자 번호의 사전순)")
for panel in (ax,bx):
    panel.set_axisbelow(True)
    panel.grid(axis="y",color="#d0dcd7",lw=.7)
    panel.spines[["top","right","left"]].set_visible(False)
    panel.spines["bottom"].set_color("#becbc5")
    panel.tick_params(length=0,labelsize=9.5,labelcolor=muted)
label(.055,.173,"원래 있던 영고유값 384개가 모두 사라졌다.",11)
label(.506,.173,"옅은 막대는 앞선 23/70 후보의 점수다.",11)
label(.055,.086,"1247 슈미트 랭크   64 → 256",12.5,bold=True)
label(.507,.086,"전체 손실   3/35 → 3/35",12.5,bold=True)
fig.savefig(HERE/"dirac-cut-scores.png",dpi=175,facecolor=bg)
