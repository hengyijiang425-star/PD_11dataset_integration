"""Sex-label check: XIST vs Y-chromosome genes per donor (pseudobulk, all cell types pooled), compared with metadata sex.
Also DDX3Y in midbrain oligodendrocytes by sex and condition (why DDX3Y stays DE after the sex covariate).
Run from the project root. Output: results/followup/sex_check_per_donor.csv, results/followup/DDX3Y_oligo_by_sex.csv"""
import numpy as np, pandas as pd
X = np.load("results/pseudobulk/pb_counts.npy"); M = pd.read_csv("results/pseudobulk/pb_meta.csv")
G = pd.read_csv("results/pseudobulk/pb_genes.csv").gene.tolist(); gi = {g: i for i, g in enumerate(G)}
Y = [g for g in ["RPS4Y1", "DDX3Y", "UTY", "KDM5D", "USP9Y", "EIF1AY", "ZFY", "NLGN4Y"] if g in gi]
S = pd.DataFrame(X).groupby(M.donor.values).sum(); lib = S.sum(axis=1)
d = pd.DataFrame({"XIST_cpm": S[gi["XIST"]] / lib * 1e6, "Y_cpm": S[[gi[g] for g in Y]].sum(axis=1) / lib * 1e6, "n_umi": lib})
cov = pd.read_csv("results/followup/donor_covariates.csv").set_index("donor")
d = d.join(cov); d["sex_meta"] = d.sex.astype(str).str.upper().str[0].map({"M": "M", "F": "F"})
d["sex_rna"] = np.where(d.Y_cpm > d.XIST_cpm, "M", "F")
d["mixed_or_low"] = (np.minimum(d.Y_cpm, d.XIST_cpm) > 0.25 * np.maximum(d.Y_cpm, d.XIST_cpm)) | ((d.Y_cpm + d.XIST_cpm) < 20)
d = d.join(M.drop_duplicates("donor").set_index("donor")[["dataset", "diagnosis", "region"]])
d.to_csv("results/followup/sex_check_per_donor.csv")
k = d.dropna(subset=["sex_meta"]); print("Y genes:", Y); print(pd.crosstab(k.sex_meta, k.sex_rna)); print("mixed/low-signal donors:", d.mixed_or_low.sum(), d[d.mixed_or_low].dataset.value_counts().to_dict())
# DDX3Y in midbrain oligodendrocytes
o = M[(M.cell_type == "Oligo") & M.region.astype(str).str.lower().str.contains("nigra|midbrain|snpc") & M.diagnosis.isin(["PD", "Control"]) & (M.n_cells >= 10)]
C = X[o.index]; cpm = C / C.sum(axis=1, keepdims=True) * 1e6
r = o[["donor", "dataset", "diagnosis"]].assign(DDX3Y=cpm[:, gi["DDX3Y"]], DDX3X=cpm[:, gi["DDX3X"]], XIST=cpm[:, gi["XIST"]]).merge(d[["sex_rna"]], left_on="donor", right_index=True)
r.to_csv("results/followup/DDX3Y_oligo_by_sex.csv", index=False)
print(r.groupby(["sex_rna", "diagnosis"])[["DDX3Y", "DDX3X"]].median().round(1)); print(r.groupby(["sex_rna", "diagnosis"]).size())
