"""Plot m=0 angular amplitudes beside the verified fixed-spin loss bounds."""
import json
from fractions import Fraction
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    dest = Path(__file__).resolve().parent
    data = json.loads((dest.parent/"research/ame84/orbital_spin/spin-bounds.json").read_text())
    fig = plt.figure(figsize=(10,4.4), facecolor="#fbfaf6")
    ink, positive, negative = "#203d43", "#117e74", "#c47843"
    fig.text(.046,.91,"Orbital shape",fontsize=19,color=ink,weight="bold")
    fig.text(.543,.91,"Fixed total spin",fontsize=19,color=ink,weight="bold")
    fig.text(.046,.84,"Angular amplitude on a meridian",fontsize=11,color=ink)
    fig.text(.543,.84,"Rigorous lower bound on the 35-cut mean loss",fontsize=11,color=ink)
    theta=np.linspace(0,2*np.pi,1441)
    c=np.cos(theta)
    for k, (name,y) in enumerate(zip(("$s$","$p_z$","$d_{z^2}$"),
                                       (np.ones_like(c),c,(3*c**2-1)/2))):
        ax=fig.add_axes([.042+.152*k,.32,.144,.38],facecolor="#fbfaf6")
        x,z=np.abs(y)*np.sin(theta),np.abs(y)*np.cos(theta)
        ax.axvline(0, color="#b6bdb8",lw=.65)
        for sign,color in ((1,positive),(-1,negative)):
            mask=sign*y>=0
            # Each sector starts and ends at a node (or the sampling seam).
            edges=np.flatnonzero(np.diff(np.r_[False,mask,False]))
            for start,stop in edges.reshape(-1,2):
                ax.fill(np.r_[0,x[start:stop],0],np.r_[0,z[start:stop],0],color=color)
        ax.set(xlim=(-1.1,1.1),ylim=(-1.1,1.1),aspect="equal")
        ax.set_axis_off()
        ax.set_title(name,fontsize=17,color=ink)
    fig.text(.046,.22,"Radius gives |amplitude|. Teal and ochre mark opposite signs.",fontsize=9.4,color=ink)
    fig.text(.046,.15,"Each site uses two orbitals and two spin projections.",fontsize=10,color=ink)
    ax=fig.add_axes([.609,.225,.345,.52],facecolor="#fbfaf6")
    values=[float(Fraction(r["loss_lower_bound"])) for r in data["fixed_spin"]]
    ax.axhline(3/35,color=negative,ls="--",lw=1.25)
    ax.text(3.68,3/35*.80,"3/35",ha="right",va="top",color=negative,fontsize=10)
    ax.scatter(range(5),values,s=53,c=[ink,ink,positive,ink,ink],zorder=4)
    for s,(val,row) in enumerate(zip(values,data["fixed_spin"])):
        ax.annotate(row["loss_lower_bound"],(s,val),xytext=(0,7),
                    textcoords="offset points",ha="center",fontsize=9,color=ink)
    ax.set(yscale="log",ylim=(.004,5),xlim=(-.4,4.4),xticks=range(5),xlabel="Total spin S")
    ax.set_yticks([.01,.1,1], labels=["0.01","0.1","1"])
    ax.spines[["top","right"]].set_visible(False)
    ax.grid(axis="y",color="#d7ddd6",lw=.65)
    fig.savefig(dest/"orbital-spin.png",dpi=175,facecolor=fig.get_facecolor())
    plt.close(fig)


if __name__=="__main__":
    main()
