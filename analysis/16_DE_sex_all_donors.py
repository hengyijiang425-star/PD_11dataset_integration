"""Midbrain pseudobulk DE on ALL donors with sex inferred from RNA (12_sex_check.py): DESeq2 ~ dataset + sex + condition.
(Age and PMI are missing for many donors, so this model trades those covariates for more donors.)
usage (project root): python analysis/16_DE_sex_all_donors.py <cell_type>   -> results/followup/DE_sexall_Midbrain_<cell_type>.csv"""
import sys, time, warnings, numpy as np, pandas as pd; warnings.filterwarnings("ignore")
from pydeseq2.dds import DeseqDataSet; from pydeseq2.ds import DeseqStats; from pydeseq2.default_inference import DefaultInference
ct = sys.argv[1]
X = np.load("results/pseudobulk/pb_counts.npy"); M = pd.read_csv("results/pseudobulk/pb_meta.csv", index_col=0); genes = pd.read_csv("results/pseudobulk/pb_genes.csv").gene.tolist()
sex = pd.read_csv("results/followup/sex_check_per_donor.csv", index_col=0)
M = M.join(sex[["sex_rna", "mixed_or_low"]], on="donor")
mid = M.region.astype(str).str.lower().str.contains("nigra|midbrain|snpc")
s = M[mid & M.diagnosis.isin(["PD", "Control"]) & (M.n_cells >= 10) & (M.cell_type == ct) & ~M.mixed_or_low.astype(bool)].copy()
s = s[s.dataset.isin([d for d, x in s.groupby("dataset") if x.diagnosis.nunique() == 2])]; s["condition"] = s.diagnosis; s["sex"] = s.sex_rna
C = pd.DataFrame(X[[M.index.get_loc(i) for i in s.index]], index=s.index, columns=genes)
C = C.loc[:, (C >= 5).sum(0) >= max(3, int(0.25 * len(C)))]
t0 = time.time()
dds = DeseqDataSet(counts=C, metadata=s[["dataset", "sex", "condition"]], design="~dataset + sex + condition", refit_cooks=True, inference=DefaultInference(n_cpus=4), quiet=True)
dds.deseq2(); st = DeseqStats(dds, contrast=["condition", "PD", "Control"], inference=DefaultInference(n_cpus=4), quiet=True); st.summary()
r = st.results_df.sort_values("pvalue"); r.insert(0, "gene", r.index); r["n_PD"] = (s.condition == "PD").sum(); r["n_Ctrl"] = (s.condition == "Control").sum(); r["datasets"] = s.dataset.nunique()
r.to_csv(f"results/followup/DE_sexall_Midbrain_{ct}.csv", index=False)
print(ct, s.condition.value_counts().to_dict(), s.dataset.nunique(), "datasets", C.shape, "DE", (r.padj < 0.05).sum(), round(time.time() - t0), "s")
