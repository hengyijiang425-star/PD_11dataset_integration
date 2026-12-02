"""Figures for the Dec 2 update: sex check + DDX3Y, pathway NES bars, DA subclusters. Run from the project root after 10, 11 and 12."""
import pandas as pd,numpy as np,matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11.5,"axes.spines.top":False,"axes.spines.right":False})
U="results/followup/"
BL,OR,GR="#1D4ED8","#C2410C","#9CA3AF"
# F1 sex check
d=pd.read_csv(U+"sex_check_per_donor.csv",index_col=0)
fig,axs=plt.subplots(1,2,figsize=(14,5.4),gridspec_kw={"width_ratios":[1,1.25]})
ax=axs[0]
for lab,c,mk in [("F",OR,"o"),("M",BL,"o")]:
    s=d[(d.sex_meta==lab)&~d.mixed_or_low]; ax.scatter(s.XIST_cpm+1,s.Y_cpm+1,s=22,c=c,label=f"metadata {lab} (n={len(s)})",alpha=.8,lw=0)
s=d[d.sex_meta.isna()&~d.mixed_or_low]; ax.scatter(s.XIST_cpm+1,s.Y_cpm+1,s=22,facecolor="none",edgecolor="#555",label=f"no sex in metadata (n={len(s)})")
s=d[d.mixed_or_low]; ax.scatter(s.XIST_cpm+1,s.Y_cpm+1,s=40,marker="x",c="#111",label=f"pooled channels, GSE235330 (n={len(s)})")
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("XIST (CPM + 1)"); ax.set_ylabel("Y-chromosome genes (CPM + 1)")
ax.legend(frameon=False,fontsize=9.5,loc="lower left"); ax.set_title("Metadata sex matches RNA in 134 / 134 donors",loc="left",fontsize=12)
r=pd.read_csv(U+"DDX3Y_oligo_by_sex.csv"); m=r[r.sex_rna=="M"]
ds=sorted(m.dataset.unique()); ax=axs[1]; rng=np.random.default_rng(0)
for i,dsn in enumerate(ds):
    for j,(dx,c) in enumerate([("Control",GR),("PD",BL)]):
        v=m[(m.dataset==dsn)&(m.diagnosis==dx)].DDX3Y; x=i+(j-.5)*.36
        ax.scatter(x+rng.uniform(-.07,.07,len(v)),v+1,s=16,c=c,lw=0,label=dx if i==0 else None)
        if len(v): ax.hlines(v.median()+1,x-.13,x+.13,color="#111",lw=2)
ax.set_yscale("log"); ax.set_xticks(range(len(ds))); ax.set_xticklabels(ds,rotation=25,ha="right"); ax.set_ylabel("DDX3Y in oligodendrocytes (CPM + 1)")
ax.legend(frameon=False,loc="upper left"); ax.set_title("Male donors only: DDX3Y is higher in PD in 7 / 7 datasets",loc="left",fontsize=12)
fig.tight_layout(); fig.savefig("results/followup/figures/sex_check.png",dpi=180)
# F2 pathways
sel=[("Astro","HALLMARK_OXIDATIVE_PHOSPHORYLATION","Oxidative phosphorylation (Hallmark)"),("Astro","KEGG_PARKINSONS_DISEASE","KEGG Parkinson's disease (mostly OXPHOS genes)"),
     ("Astro","REACTOME_SELECTIVE_AUTOPHAGY","Selective autophagy (Reactome)"),("Astro","GOBP_AUTOPHAGY_OF_MITOCHONDRION","Mitophagy (GO)"),
     ("Oligo","GOBP_CHAPERONE_MEDIATED_PROTEIN_FOLDING","Chaperone-mediated protein folding (GO)"),("Oligo","REACTOME_HSF1_ACTIVATION","HSF1 activation (Reactome)"),
     ("Oligo","REACTOME_TAK1_ACTIVATES_NFKB_BY_PHOSPHORYLATION_AND_ACTIVATION_OF_IKKS_COMPLEX","TAK1 → NF-κB activation (Reactome)"),("Oligo","GOBP_TOLL_LIKE_RECEPTOR_SIGNALING_PATHWAY","Toll-like receptor signalling (GO)"),
     ("Micro_PVM","REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION","MHC class II antigen presentation (Reactome)")]
rows=[]
for ct,t,lab in sel:
    g=pd.read_csv(f"results/followup/pathways/GSEA_{ct}.csv").set_index("Term").loc[t]; rows.append((ct,lab,g.NES,g["FDR q-val"]))
fig,ax=plt.subplots(figsize=(12.5,5.6))
cols={"Astro":"#0F766E","Oligo":"#7C3AED","Micro_PVM":"#B45309"}
for i,(ct,lab,nes,q) in enumerate(rows):
    ax.barh(i,nes,color=cols[ct],height=.65); ax.text(nes+(0.05 if nes>0 else -0.05),i,f"FDR {q:.3f}" if q>=0.001 else "FDR < 0.001",va="center",ha="left" if nes>0 else "right",fontsize=9.5,color="#333")
ax.set_yticks(range(len(rows))); ax.set_yticklabels([f"{ct} · {lab}" for ct,lab,_,_ in rows]); ax.invert_yaxis(); ax.axvline(0,color="#444",lw=.8)
ax.set_xlim(-3.4,3.4); ax.set_xlabel("Normalised enrichment score (GSEA, PD vs control; > 0 = up in PD)")
ax.set_title("Midbrain glia: pathways from the model with age, sex and PMI",loc="left",fontsize=12)
fig.tight_layout(); fig.savefig("results/followup/figures/pathways.png",dpi=180)
# F3 DA subclusters
o=pd.read_csv(U+"DA_subclusters.csv",index_col=0)
fig,axs=plt.subplots(1,3,figsize=(15,4.8))
pal=dict(zip(sorted(o.dataset.unique()),plt.cm.tab10.colors))
for dsn,c in pal.items():
    s=o[o.dataset==dsn]; axs[0].scatter(s.UMAP_1,s.UMAP_2,s=5,color=c,label=dsn,lw=0)
axs[0].legend(markerscale=3,fontsize=8,frameon=False,loc="upper left",bbox_to_anchor=(1,1)); axs[0].set_title("DA nuclei by dataset",loc="left")
for k in sorted(o.leiden.unique()):
    s=o[o.leiden==k]; axs[1].scatter(s.UMAP_1,s.UMAP_2,s=5,lw=0); axs[1].text(s.UMAP_1.median(),s.UMAP_2.median(),str(k),fontsize=10,weight="bold")
axs[1].set_title("Leiden clusters",loc="left")
for dx,c in [("Control",GR),("PD",BL)]:
    s=o[o.diagnosis==dx]; axs[2].scatter(s.UMAP_1,s.UMAP_2,s=5,color=c,label=dx,lw=0)
axs[2].legend(markerscale=3,frameon=False); axs[2].set_title("PD vs control",loc="left")
for a in axs: a.set_xticks([]); a.set_yticks([]); a.set_xlabel("UMAP 1"); a.set_ylabel("UMAP 2")
fig.tight_layout(); fig.savefig("results/followup/figures/da_subclusters.png",dpi=170)
