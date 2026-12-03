"""DDX3Y (and DDX3X) in male donors, every midbrain cell type: log2(CPM + 1) ~ PD + dataset (OLS); sex from RNA (12_sex_check.py).
Run from the project root. Output: results/followup/DDX3Y_by_celltype_males.csv"""
import numpy as np, pandas as pd, statsmodels.formula.api as smf
X = np.load("results/pseudobulk/pb_counts.npy"); M = pd.read_csv("results/pseudobulk/pb_meta.csv")
G = pd.read_csv("results/pseudobulk/pb_genes.csv").gene.tolist(); gi = {g: i for i, g in enumerate(G)}
sex = pd.read_csv("results/followup/sex_check_per_donor.csv", index_col=0)
M = M.join(sex[["sex_rna", "mixed_or_low"]], on="donor")
mid = M.region.astype(str).str.lower().str.contains("nigra|midbrain|snpc") & M.diagnosis.isin(["PD", "Control"]) & (M.n_cells >= 10) & (M.sex_rna == "M") & ~M.mixed_or_low.astype(bool)
rows = []
for ct, s in M[mid].groupby("cell_type"):
    s = s[s.dataset.isin([d for d, x in s.groupby("dataset") if x.diagnosis.nunique() == 2])].copy()
    vc = s.diagnosis.value_counts()
    if vc.get("PD", 0) < 4 or vc.get("Control", 0) < 4: continue
    Cm = X[s.index]; cpm = Cm / Cm.sum(axis=1, keepdims=True) * 1e6; s["PD"] = (s.diagnosis == "PD").astype(int)
    for g in ["DDX3Y", "DDX3X", "UTY", "KDM5D", "EIF1AY"]:
        s["y"] = np.log2(cpm[:, gi[g]] + 1); f = smf.ols("y ~ PD + C(dataset)", s).fit()
        med = s.groupby("PD").y.median()
        rows.append(dict(cell_type=ct, gene=g, donors_PD=int(s.PD.sum()), donors_Ctrl=int((1 - s.PD).sum()), datasets=s.dataset.nunique(),
                         log2FC=round(f.params.PD, 3), p=f.pvalues.PD,
                         datasets_higher_in_PD=int(sum(x[x.PD == 1].y.median() > x[x.PD == 0].y.median() for _, x in s.groupby("dataset")))))
R = pd.DataFrame(rows); R.to_csv("results/followup/DDX3Y_by_celltype_males.csv", index=False)
pd.set_option("display.width", 200); print(R.round(4).to_string(index=False))
