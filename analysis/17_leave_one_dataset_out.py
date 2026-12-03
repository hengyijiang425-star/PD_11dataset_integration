"""Leave-one-dataset-out for the key midbrain DE genes (DESeq2 ~ dataset + sex + condition, all donors, sex from RNA).
usage (project root): python analysis/17_leave_one_dataset_out.py <cell_type> <gene,gene,...>  -> appends to results/followup/LODO_DE.csv"""
import os, sys, warnings, numpy as np, pandas as pd; warnings.filterwarnings("ignore")
from pydeseq2.dds import DeseqDataSet; from pydeseq2.ds import DeseqStats; from pydeseq2.default_inference import DefaultInference
ct, keep = sys.argv[1], sys.argv[2].split(",")
X = np.load("results/pseudobulk/pb_counts.npy"); M = pd.read_csv("results/pseudobulk/pb_meta.csv", index_col=0); genes = pd.read_csv("results/pseudobulk/pb_genes.csv").gene.tolist()
sex = pd.read_csv("results/followup/sex_check_per_donor.csv", index_col=0); M = M.join(sex[["sex_rna", "mixed_or_low"]], on="donor")
mid = M.region.astype(str).str.lower().str.contains("nigra|midbrain|snpc")
S0 = M[mid & M.diagnosis.isin(["PD", "Control"]) & (M.n_cells >= 10) & (M.cell_type == ct) & ~M.mixed_or_low.astype(bool)].copy()
S0 = S0[S0.dataset.isin([d for d, x in S0.groupby("dataset") if x.diagnosis.nunique() == 2])]; S0["condition"] = S0.diagnosis; S0["sex"] = S0.sex_rna
rows = []
for drop in ["none"] + sorted(S0.dataset.unique()):
    s = S0[S0.dataset != drop]
    C = pd.DataFrame(X[[M.index.get_loc(i) for i in s.index]], index=s.index, columns=genes)
    C = C.loc[:, (C >= 5).sum(0) >= max(3, int(0.25 * len(C)))]
    dds = DeseqDataSet(counts=C, metadata=s[["dataset", "sex", "condition"]], design="~dataset + sex + condition", refit_cooks=True, inference=DefaultInference(n_cpus=4), quiet=True)
    dds.deseq2(); st = DeseqStats(dds, contrast=["condition", "PD", "Control"], inference=DefaultInference(n_cpus=4), quiet=True); st.summary()
    r = st.results_df
    for g in keep:
        if g in r.index: rows.append(dict(cell_type=ct, dropped=drop, gene=g, donors=len(s), log2FC=r.loc[g, "log2FoldChange"], pvalue=r.loc[g, "pvalue"], padj=r.loc[g, "padj"]))
    print(ct, "drop", drop, flush=True)
out = "results/followup/LODO_DE.csv"; R = pd.DataFrame(rows)
if os.path.exists(out): R = pd.concat([pd.read_csv(out).query("cell_type != @ct"), R])
R.to_csv(out, index=False)
