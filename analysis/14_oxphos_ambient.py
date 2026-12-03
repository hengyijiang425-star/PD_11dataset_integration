"""Is lower OXPHOS in PD midbrain astrocytes driven by ambient neuronal RNA or nucleus quality?
Per donor x cell type (pseudobulk): OXPHOS score = log2 share of counts from Hallmark OXPHOS genes (CPM);
ambient proxy = log2 CPM of neuron-only genes (SNAP25, SYT1, RBFOX3, STMN2, GAP43, NEFL, NEFM, SYN1);
depth = log2 mean UMIs per nucleus. Models (OLS): score ~ PD + dataset [+ ambient] [+ depth].
Run from the project root. Output: results/followup/oxphos_ambient_models.csv, oxphos_ambient_per_donor.csv"""
import numpy as np, pandas as pd, statsmodels.formula.api as smf
X = np.load("results/pseudobulk/pb_counts.npy"); M = pd.read_csv("results/pseudobulk/pb_meta.csv")
G = pd.read_csv("results/pseudobulk/pb_genes.csv").gene.tolist(); gi = {g: i for i, g in enumerate(G)}
sets = {l.split("\t")[0]: l.rstrip("\n").split("\t")[2:] for l in open("results/followup/msigdb_v7.5.1_H_GOBP_KEGG_REACTOME.gmt")}
OX = [gi[g] for g in sets["HALLMARK_OXIDATIVE_PHOSPHORYLATION"] if g in gi]
NEU = [gi[g] for g in ["SNAP25", "SYT1", "RBFOX3", "STMN2", "GAP43", "NEFL", "NEFM", "SYN1"] if g in gi]
mid = M.region.astype(str).str.lower().str.contains("nigra|midbrain|snpc") & M.diagnosis.isin(["PD", "Control"]) & (M.n_cells >= 10)
rows, per = [], []
for ct in ["Astro", "Oligo", "Micro_PVM", "OPC"]:
    s = M[mid & (M.cell_type == ct)].copy()
    s = s[s.dataset.isin([d for d, x in s.groupby("dataset") if x.diagnosis.nunique() == 2])]
    Cm = X[s.index]; lib = Cm.sum(axis=1)
    s["oxphos"] = np.log2(Cm[:, OX].sum(axis=1) / lib * 1e6); s["ambient"] = np.log2(Cm[:, NEU].sum(axis=1) / lib * 1e6 + 1)
    s["depth"] = np.log2(lib / s.n_cells); s["PD"] = (s.diagnosis == "PD").astype(int); s["cell_type"] = ct
    per.append(s)
    amb = smf.ols("ambient ~ PD + C(dataset)", s).fit()
    for name, f in [("dataset", "oxphos ~ PD + C(dataset)"), ("+ ambient", "oxphos ~ PD + C(dataset) + ambient"),
                    ("+ depth", "oxphos ~ PD + C(dataset) + depth"), ("+ ambient + depth", "oxphos ~ PD + C(dataset) + ambient + depth")]:
        fit = smf.ols(f, s).fit()
        rows.append(dict(cell_type=ct, model=name, donors=len(s), PD_coef=round(fit.params.PD, 3), PD_p=fit.pvalues.PD,
                         ambient_coef=round(fit.params.get("ambient", np.nan), 3), ambient_p=fit.pvalues.get("ambient", np.nan),
                         ambient_PD_vs_ctrl=round(amb.params.PD, 3), ambient_PD_p=amb.pvalues.PD))
R = pd.DataFrame(rows); R.to_csv("results/followup/oxphos_ambient_models.csv", index=False)
pd.concat(per)[["donor", "dataset", "diagnosis", "cell_type", "n_cells", "oxphos", "ambient", "depth"]].to_csv("results/followup/oxphos_ambient_per_donor.csv", index=False)
pd.set_option("display.width", 200); print(R.round(4).to_string(index=False))
