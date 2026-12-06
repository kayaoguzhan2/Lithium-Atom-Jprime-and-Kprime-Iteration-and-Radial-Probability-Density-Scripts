import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
REF=-203.49; HF=-202.26
def err(e): return abs(e-REF)/abs(REF)*100
def bars(fname, labels, vals, colors, hatch=None, hf=False):
    fig,ax=plt.subplots(figsize=(11 if len(vals)>5 else 10,6))
    b=ax.bar(range(len(vals)),vals,width=0.6,color=colors,edgecolor="black")
    if hatch:
        for i in hatch: b[i].set_hatch("//"); b[i].set_facecolor("white")
    for i,v in enumerate(vals):
        t=f"{v:.2f} eV" if i==len(vals)-1 else f"Error: {err(v):.2f}%\n{v:.2f} eV"
        ax.text(i,v-3,t,ha="center",va="top",fontsize=9,fontweight="bold",color="black")
    ax.axhline(REF,color="tab:green",ls="--",lw=1.2,label=f"Exact non-relativistic ({REF} eV)")
    if hf: ax.axhline(HF,color="tab:red",ls=":",lw=1.2,label=f"Hartree–Fock limit ({HF} eV)")
    ax.set_xticks(range(len(vals))); ax.set_xticklabels(labels)
    ax.set_ylabel("Total Energy (eV)",fontsize=12,fontweight="bold"); ax.set_ylim(-310,20)
    ax.grid(axis="y",ls="--",alpha=0.5); ax.legend(loc="lower right")
    fig.tight_layout(); fig.savefig("figures/"+fname,dpi=150); plt.close(fig)
bars("figure1.png",
     ["Zeroth order\n(unperturbed)","First order","Second order\n(partial: 2s→s)","Second order\n(complete E$^{(2)}$, lit.)","Exact\nnon-relativistic"],
     [-275.51,-192.01,-199.00,-203.13,REF],["#7a7a7a","orange","deepskyblue","white","#9334e6"],hatch=[3])
bars("figure3.png",
     ["Zeroth order","First order","Second order\n(partial: 2s→s)","Variational\n(1 parameter)","Variational\n(2 parameters)","Exact\nnon-relativistic"],
     [-275.51,-192.01,-199.00,-198.35,-201.19,REF],["#7a7a7a","orange","deepskyblue","#e377c2","#9334e6","#2e7d32"],hf=True)
d=np.loadtxt("pt2_convergence.dat")
fig,ax=plt.subplots(figsize=(8,5))
ax.plot(d[:,0],d[:,5],"o-",ms=3,color="deepskyblue",label="Cumulative sum over bound $ns$ states")
ax.axhline(-4.683,color="tab:blue",ls="--",lw=1,label="Converged bound-state sum (−4.68 eV)")
ax.axhline(-6.989,color="tab:red",ls="--",lw=1,label="Complete $2s\\to s$ channel incl. continuum (−6.99 eV)")
ax.set_xscale("log"); ax.set_xlabel("Highest principal quantum number $n_{\\max}$"); ax.set_ylabel("$E^{(2)}_{2s\\to ns}$ cumulative (eV)")
ax.set_ylim(-7.5,-2.8); ax.grid(alpha=0.4); ax.legend(); fig.tight_layout(); fig.savefig("figures/figure4_convergence.png",dpi=150)
