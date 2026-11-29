"""Rigid spherical acoustic cavity, pressure nodal surfaces and tetrahedral sampling."""
from pathlib import Path
import json,subprocess
from itertools import combinations,product
import numpy as np
from scipy.optimize import brentq
from scipy.special import spherical_jn
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap
OUT=Path(__file__).resolve().parent
def roots(l):
    def zero(deriv):
        x=np.linspace(.001,15,1500);y=spherical_jn(l,x,derivative=deriv)
        return [brentq(lambda t:spherical_jn(l,t,derivative=deriv),a,b,xtol=2e-14)
                for a,b in zip(x[:-1][y[:-1]*y[1:]<0],x[1:][y[:-1]*y[1:]<0])]
    k=zero(True)[1]; r=zero(False)[0]/k
    assert abs(spherical_jn(l,k,True))<2e-14 and len([v for v in zero(False) if v<k])==1
    return {'ell':l,'kR':k,'nodal_radius_by_R':r}
def main():
    modes=[roots(1),roots(2)]
    (OUT/'acoustic.json').write_text(json.dumps(modes,indent=2)+'\n')
    font=Path(subprocess.check_output(['fc-match','-f','%{file}','NanumGothic'],text=True))
    font_manager.fontManager.addfont(font)
    plt.rcParams.update({'font.family':font_manager.FontProperties(fname=font).get_name(),'axes.unicode_minus':False})
    fig=plt.figure(figsize=(12,7.2),facecolor='#faf8f2')
    ink='#1c3946'; teal='#137e86'; orange='#b5512c'
    fig.text(.05,.928,'구 안에서 마디는 선이 아니라 면이 된다',fontsize=25,color=ink,weight='bold')
    fig.text(.052,.870,'단단한 벽을 가진 구형 음향 공동의 두 번째 양의 방사 고유값을 사용했다. 각도에 따른 모드가 바뀌면 마디면도 바뀐다.',fontsize=11,color=ink)
    cmap=LinearSegmentedColormap.from_list('p',['#087783','#f3eee2','#cc622c'])
    X,Z=np.meshgrid(np.linspace(-1,1,401),np.linspace(-1,1,401))
    R=np.sqrt(X*X+Z*Z);n=np.divide(Z,R,out=np.zeros_like(R),where=R!=0)
    v=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3)
    for i,mode in enumerate(modes):
        l=mode['ell'];r=mode['nodal_radius_by_R'];left=.045+.30*i
        fig.text(left+.015,.782,('쌍극자  ·  평면과 구면','사중극자  ·  원뿔과 구면')[i],fontsize=14,weight='bold',color=ink)
        ax=fig.add_axes([left,.379,.27,.385],projection='3d')
        def shell(radius,cut,alpha,color):
            u,t=np.meshgrid(np.linspace(0,1.60*np.pi if cut else 2*np.pi,46),np.linspace(0,np.pi,25))
            x,y,z=radius*np.sin(t)*np.cos(u),radius*np.sin(t)*np.sin(u),radius*np.cos(t)
            ax.plot_wireframe(x,y,z,rstride=3,cstride=4,color=color,lw=.58,alpha=alpha)
            if cut:ax.plot_surface(x,y,z,color=color,alpha=.12,linewidth=0,shade=False)
        shell(1,False,.28,'#526667');shell(r,True,.75,teal)
        u,rad=np.meshgrid(np.linspace(0,2*np.pi,50),np.linspace(0,1,10))
        for nz in ([0] if l==1 else [1/np.sqrt(3),-1/np.sqrt(3)]):
            x=rad*np.sqrt(1-nz*nz)*np.cos(u);y=rad*np.sqrt(1-nz*nz)*np.sin(u);z=rad*nz
            ax.plot_wireframe(x,y,z,rstride=3,cstride=6,color=orange,alpha=.55,lw=.6)
            ax.plot_surface(x,y,z,color=orange,alpha=.12,shade=False)
        ax.set_box_aspect((1,1,1));ax.set_axis_off();ax.set_facecolor('#faf8f2');ax.view_init(20,-53)
        fig.text(left+.04,.349,f'내부 마디 구면  r/R = {r:.3f}',fontsize=11,color=teal)
        a=fig.add_axes([left+.045,.088,.178,.22])
        amp=spherical_jn(l,mode['kR']*R)*(n if l==1 else (3*n*n-1)/2)
        amp=np.ma.masked_where(R>1,amp);s=float(np.max(np.abs(amp)))
        a.imshow(amp,origin='lower',extent=(-1,1,-1,1),cmap=cmap,vmin=-s,vmax=s)
        a.contour(X,Z,amp,[0],colors=[ink],linewidths=.75)
        a.set(aspect='equal',xticks=[],yticks=[]);a.set_axis_off()
    fig.text(.667,.782,'정사면체로 읽은 네 준위',fontsize=14,weight='bold',color=ink)
    a=fig.add_axes([.65,.385,.30,.36],projection='3d')
    for j,k in combinations(range(4),2): a.plot(*v[[j,k]].T,color=teal,lw=1.65)
    for j,x in enumerate(v):
        a.scatter(*x,s=55,color=orange);a.text(*(1.17*x),f' {j}',color=ink,fontsize=13)
    a.set_axis_off();a.set_box_aspect((1,1,1));a.view_init(18,-64);a.set_facecolor('#faf8f2')
    fig.text(.665,.325,'쌍극자 세 모드를 같은 반지름에서 읽으면\n그 값이 방향 벡터의 세 성분에 비례한다.',fontsize=11,color=ink,linespacing=1.5)
    fig.text(.665,.192,'서로 다른 꼭짓점 사이 내적은 모두 -1/3.\n세 방향의 부호 있는 부피는 거울반사 때\n부호가 뒤집혀 방향 정보를 더 담는다.',fontsize=11,color=ink,linespacing=1.45)
    fig.text(.049,.038,'아래 원은 중심을 지나는 수직 단면이다. 청록과 주황은 음압의 두 부호, 검은 선은 음압 0을 뜻한다.',fontsize=10,color=ink)
    fig.savefig(OUT/'spherical-nodes.png',dpi=155,facecolor=fig.get_facecolor())

if __name__=='__main__':main()
