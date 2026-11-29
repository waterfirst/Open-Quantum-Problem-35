"""Nodal lines of a simply supported square plate and exact AME cut penalties."""
from itertools import combinations
from pathlib import Path
import subprocess
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager,patches
import numpy as np

out=Path(__file__).resolve().parent
font=Path(subprocess.check_output(['fc-match','-f','%{file}','NanumGothic'],text=True))
font_manager.fontManager.addfont(font)
plt.rcParams.update({'font.family':font_manager.FontProperties(fname=font).get_name(),'axes.unicode_minus':False})
r=json.loads((out/'results.json').read_text())['example']
ink='#173840';paper='#f7f5ee';sea='#134b50';sand='#ffe1a3';red='#b35331'
fig=plt.figure(figsize=(10.4,6.7),facecolor=paper)
fig.text(.058,.91,'클라드니 도형의 마디는 어떻게 움직일까?',weight='bold',fontsize=25,color=ink)
fig.text(.06,.848,'단순지지 정사각판의 같은 공명 주파수에서 두 정상파를 합성했다. 밝은 선은 변위가 0인 곳이다.',fontsize=11,color=ink)
x=np.linspace(.001,.999,601);X,Y=np.meshgrid(x,x)
base=np.sin(3*np.pi*X)*np.sin(5*np.pi*Y)
swapped=np.sin(5*np.pi*X)*np.sin(3*np.pi*Y)
for j,(field,title) in enumerate([(base,'모드 (3,5)'),(base+swapped,'(3,5) + (5,3)'),(base-swapped,'(3,5) - (5,3)')]):
    left=.06+.305*j
    ax=fig.add_axes([left,.437,.27,.35],facecolor=sea)
    ax.contour(X,Y,field,levels=[0],colors=[sand],linewidths=1.8)
    ax.set(xlim=(0,1),ylim=(0,1),xticks=[],yticks=[],aspect='equal')
    for edge in ax.spines.values():edge.set_color(sea)
    ax.set_title(title,fontsize=12,color=ink,pad=7)
fig.text(.058,.335,'AME 후보에서 같은 원리를 시험하면',weight='bold',fontsize=17,color=ink)
fig.text(.06,.28,'칸 하나가 4 대 4 분할 하나다. 녹색은 최대 얽힘, 주황색은 상쇄가 덜 된 분할이다.',fontsize=10.5,color=ink)
cuts=[''.join(str(i) for i in (1,)+c) for c in combinations(range(2,9),3)]
for row,(title,failed,loss) in enumerate([('기존 후보',{'1247'},'3/35'),('네 모드 합성',set(r['penalties']),'6/35')]):
    y=.19-row*.075
    fig.text(.06,y,title,fontsize=11,color=ink,va='center')
    for i,cut in enumerate(cuts):
        rect=patches.Rectangle((.207+i*.0181,y-.013),.0148,.026,transform=fig.transFigure,
                               facecolor=red if cut in failed else '#418880',linewidth=0)
        fig.add_artist(rect)
    fig.text(.869,y,'손실 '+loss,fontsize=11,va='center',color=ink)
fig.text(.06,.043,'네 모드 합성에서 1247 분할은 복구되고, 1256과 1345 분할에서 각각 손실 기여 3이 생긴다.',fontsize=10,color=ink)
fig.savefig(out/'chladni.png',dpi=160,facecolor=paper)
