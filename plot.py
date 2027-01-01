"""Draw critical_dimension.png and family_map.png. usage: plot.py"""
from pathlib import Path
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from mpmath import inf
from flint import fmpq
from dc import branches, dc, crossings
import hyper
fig,ax=plt.subplots(1,2,figsize=(11,4.4)); cols={2:"#2a6fbb",4:"#c0392b",5:"#d98200",3:"#2e8b57"}
m=np.linspace(-1,1/3,500); ax[0].plot(m,[float(dc(x)) for x in m],color="#222",lw=2)
for x,y,t,o in((-1,26,"bosonic string: 26",(8,-3)),(0,10,"type-I value: 10",(8,4)),(1/3,6.4,"32/5",(-32,-4))):
    ax[0].plot(x,y,"o",color="#222"); ax[0].annotate(t,(x,y),xytext=o,textcoords="offset points")
ax[0].fill_between(m,3,[float(dc(x)) for x in m],color="#2a6fbb",alpha=.1); ax[0].text(-.75,8,"all coefficients ≥ 0")
ax[0].set(xlabel="external mass$^2$ (units of 1/α')",ylabel="spacetime dimension D",title="Critical dimension",ylim=(3,28))
m=np.linspace(-.57,-.35,400); B=[branches(x) for x in m]
for k,c in cols.items(): ax[1].plot(m,[float(b[k]-min(b.values())) if b[k]!=inf else np.nan for b in B],color=c,lw=2,label=f"level {k} scalar")
for x in crossings(): ax[1].axvline(float(x),color="#999",lw=.8,ls=":")
ax[1].set(ylim=(-.005,.15),xlabel="external mass$^2$ (units of 1/α')",ylabel="D above the critical dimension",title="Which level sets the bound (0 = binding)"); ax[1].legend(frameon=False)
for a in ax: a.spines[["top","right"]].set_visible(False)
fig.tight_layout(); fig.savefig(Path(__file__).with_name("critical_dimension.png"),dpi=130)

MU=[fmpq(i-45,45) for i in range(61)]; G=[fmpq(i,20) for i in range(41)]
grid=[[hyper.dc(g,mu,14) for mu in MU] for g in G]
x=np.array([[float(mu) for mu in MU]]*len(G)); y=np.array([[float((g-1-mu)/2) for mu in MU] for g in G]); D=np.array([[c[0] for c in row] for row in grid])
spin=np.array([[min(j for _,j in c[1]) for c in row] for row in grid])
fig,ax=plt.subplots(1,2,figsize=(11.5,4.8),sharey=True)
cs=ax[0].contourf(x,y,D,levels=[2,4,5,7,10,15,20,26,32,38,46],cmap="Blues"); fig.colorbar(cs,ax=ax[0],label="critical dimension",ticks=cs.levels)
ax[0].contour(x,y,D,levels=[4,10,26],colors="#222",linewidths=1)
sp=ax[1].contourf(x,y,spin,levels=np.arange(-.5,spin.max()+1),cmap="Oranges"); fig.colorbar(sp,ax=ax[1],label="lowest spin that turns negative first",ticks=range(spin.max()+1))
for a in ax:
    a.fill_between([-1,1/3],-.75,[0,-2/3],color="#999",alpha=.45,lw=0); a.text(-.97,-.62,"negative in every dimension",fontsize=8)
    a.axhline(0,color="#c0392b",lw=1,ls="--"); a.set(xlabel="external mass$^2$ m² (units of 1/α')",xlim=(-1,1/3),ylim=(-.75,1))
for m,r,t,o in ((-1,0,"bosonic string, 26",(6,6)),(-1/3,-1/3,"type I, 10",(7,3)),(0,0,"Veneziano m²=0, 10",(-72,7)),(0,-.5,"D = 5",(6,3))):
    ax[0].plot(m,r,"o",color="#c0392b",clip_on=False); ax[0].annotate(t,(m,r),xytext=o,textcoords="offset points",fontsize=8)
ax[0].set(ylabel="deformation r (r = 0: Veneziano)",title="Critical dimension of the family"); ax[1].set_title("Which spin sets it")
fig.tight_layout(); fig.savefig(Path(__file__).with_name("family_map.png"),dpi=130)
