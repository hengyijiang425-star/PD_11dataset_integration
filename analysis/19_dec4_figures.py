"""Figures for the Dec 4 update: OXPHOS vs ambient RNA, DDX3Y by cell type (males), leave-one-dataset-out forest. Run from the project root after 14-18."""
import pandas as pd,numpy as np,matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, statsmodels.formula.api as smf
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11.5,"axes.spines.top":False,"axes.spines.right":False})
import os
U="results/followup/"; os.makedirs(U+"figures",exist_ok=True)
BL,OR,GR="#1D4ED8","#C2410C","#9CA3AF"
# F4 OXPHOS
d=pd.read_csv(U+"oxphos_ambient_per_donor.csv"); d["PD"]=(d.diagnosis=="PD").astype(int)
cts=["Astro","Oligo","Micro_PVM","OPC"]; res=[]
for ct in cts:
    s=d[d.cell_type==ct]
    for lab,f in [("dataset only","oxphos ~ PD + C(dataset)"),("+ ambient neuronal RNA + depth","oxphos ~ PD + C(dataset) + ambient + depth")]:
        m=smf.ols(f,s).fit(); ci=m.conf_int().loc["PD"]; res.append((ct,lab,m.params.PD,ci[0],ci[1],m.pvalues.PD,len(s)))
fig,axs=plt.subplots(1,2,figsize=(14,5.6),gridspec_kw={"width_ratios":[1.4,1]})
ax=axs[0]
for i,ct in enumerate(cts):
    for j,(lab,c) in enumerate([("dataset only",GR),("+ ambient neuronal RNA + depth",BL)]):
        r=[x for x in res if x[0]==ct and x[1]==lab][0]; y=i+(j-.5)*.3
        ax.errorbar(r[2],y,xerr=[[r[2]-r[3]],[r[4]-r[2]]],fmt="o",color=c,ms=7,capsize=3,label=lab if i==0 else None)
        ax.text(0.62,y,f"p = {r[5]:.3f}" if r[5]>=0.001 else "p < 0.001",va="center",fontsize=9.5,color="#333")
ax.axvline(0,color="#444",lw=.8); ax.set_yticks(range(len(cts))); ax.set_yticklabels([f"{c} (n={[x for x in res if x[0]==c][0][6]})" for c in cts]); ax.invert_yaxis()
ax.set_xlim(-.45,.8); ax.set_xlabel("PD effect on OXPHOS score (log2), 95% CI"); ax.legend(frameon=False,loc="upper center",bbox_to_anchor=(0.5,-0.13),ncol=2,fontsize=10)
ax.set_title("OXPHOS is lower only in PD astrocytes",loc="left",fontsize=12)
ax=axs[1]; s=d[d.cell_type=="Astro"]
rng=np.random.default_rng(0)
for j,(dx,c) in enumerate([("Control",GR),("PD",BL)]):
    v=s[s.diagnosis==dx].ambient; ax.scatter(j+rng.uniform(-.15,.15,len(v)),v,s=22,c=c,lw=0); ax.hlines(v.median(),j-.28,j+.28,color="#111",lw=2)
m=smf.ols("ambient ~ PD + C(dataset)",s).fit()
ax.set_xticks([0,1]); ax.set_xticklabels(["Control","PD"]); ax.set_xlim(-.6,1.6); ax.set_ylabel("Neuron-only genes in astrocytes, log2(CPM + 1)")
ax.set_title(f"Neuronal ambient RNA in astrocytes\nsame in PD and control (p = {m.pvalues.PD:.2f})",loc="left",fontsize=12)
fig.tight_layout(); fig.savefig(U+"figures/oxphos_ambient.png",dpi=180)
for r in res: print(r)
# F5 DDX3Y by cell type
q=pd.read_csv(U+"DDX3Y_by_celltype_males.csv")
genes=["DDX3Y","DDX3X","UTY","KDM5D","EIF1AY"]; cts2=["Oligo","Astro","OPC","Micro_PVM"]
fig,ax=plt.subplots(figsize=(8.6,4.4))
for i,ct in enumerate(cts2):
    for j,g in enumerate(genes):
        r=q[(q.cell_type==ct)&(q.gene==g)].iloc[0]; sz=60+min(-np.log10(r.p),6)*80
        ax.scatter(j,i,s=sz,c=[r.log2FC],cmap="RdBu_r",vmin=-1.2,vmax=1.2,edgecolor="#333",lw=.6)
        ax.text(j,i+.38,f"{r.log2FC:+.2f}" + ("*" if r.p<0.05 else ""),ha="center",fontsize=9.5)
ax.set_xticks(range(len(genes))); ax.set_xticklabels(genes); ax.set_yticks(range(len(cts2)))
ax.set_yticklabels([f"{c} ({int(q[q.cell_type==c].donors_PD.iloc[0])} vs {int(q[q.cell_type==c].donors_Ctrl.iloc[0])})" for c in cts2])
ax.set_ylim(len(cts2)-.4,-.6); ax.set_xlim(-.6,len(genes)-.4)
for s_ in ["top","right","left","bottom"]: ax.spines[s_].set_visible(False)
ax.tick_params(length=0); ax.set_title("Male donors: log2FC PD vs control (* p < 0.05; dot size = −log10 p)",loc="left",fontsize=11.5)
fig.tight_layout(); fig.savefig(U+"figures/ddx3y_celltypes.png",dpi=180)
# F6 LODO forest
L=pd.read_csv(U+"LODO_DE.csv"); C=pd.read_csv(U+"LODO_DA_composition.csv")
items=[("Composition","DA neurons (share of nuclei)",C.rename(columns={"coef":"log2FC","p":"pvalue"}))]
order=[("Micro_PVM","GPNMB"),("Micro_PVM","CALCOCO2"),("Micro_PVM","SCARB2"),("Astro","PSAT1"),("Astro","SLC7A11"),("Oligo","SLC38A2"),("Oligo","IRS2"),("Oligo","ABCC8"),("Oligo","DDX3Y")]
for ct,g in order: items.append((ct,g,L[(L.cell_type==ct)&(L.gene==g)]))
fig,ax=plt.subplots(figsize=(11,6.2))
for i,(ct,g,t) in enumerate(items):
    full=t[t.dropped=="none"].iloc[0]; rest=t[t.dropped!="none"]
    ax.hlines(i,rest.log2FC.min(),rest.log2FC.max(),color=GR,lw=6,alpha=.6)
    ax.scatter(rest.log2FC,[i]*len(rest),s=16,c="#555",zorder=3)
    ax.scatter(full.log2FC,i,s=70,c=OR,zorder=4,marker="D")
    ax.text(1.95,i,f"max p {rest.pvalue.max():.3f}" if rest.pvalue.max()>=0.001 else "max p < 0.001",va="center",fontsize=9.5)
ax.axvline(0,color="#444",lw=.8); ax.set_yticks(range(len(items))); ax.set_yticklabels([f"{c} · {g}" if c!="Composition" else g for c,g,_ in items]); ax.invert_yaxis()
ax.set_xlim(-2,2.5); ax.set_xlabel("Effect size (log2FC for genes; logit coefficient for DA share)")
ax.scatter([],[],c=OR,marker="D",label="all datasets"); ax.scatter([],[],c="#555",s=16,label="each dataset left out")
ax.legend(frameon=False,loc="lower left"); ax.set_title("No single dataset drives the main results",loc="left",fontsize=12)
fig.tight_layout(); fig.savefig(U+"figures/lodo.png",dpi=180)
