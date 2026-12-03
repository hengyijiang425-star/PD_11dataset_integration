"""Leave-one-dataset-out for the midbrain DA neuron result (same model as 04_composition_test.py:
empirical logit of the donor's DA share ~ PD + C(dataset), OLS). Run from the project root.
Output: results/followup/LODO_DA_composition.csv"""
import numpy as np, pandas as pd, statsmodels.formula.api as smf
d = pd.read_csv("results/composition_test/donor_celltype_proportions.csv")
d = d[(d.region_group == "Midbrain") & d.diagnosis.isin(["PD", "Control"])].copy()
d["n"] = d.donor.map(pd.read_csv("results/pseudobulk/pb_meta.csv").groupby("donor").n_cells.sum())
d = d.dropna(subset=["n"]); d["PD"] = (d.diagnosis == "PD").astype(int)
d = d[d.dataset.isin([x for x, g in d.groupby("dataset") if g.PD.nunique() == 2])]
k = d.DA_Neu * d.n; d["y"] = np.log((k + .5) / (d.n - k + .5))
rows = []
for drop in ["none"] + sorted(d.dataset.unique()):
    s = d[d.dataset != drop]; f = smf.ols("y ~ PD + C(dataset)", s).fit()
    rows.append(dict(dropped=drop, donors_PD=int(s.PD.sum()), donors_Ctrl=int((1 - s.PD).sum()), datasets=s.dataset.nunique(),
                     pct_PD=round(100 * s[s.PD == 1].DA_Neu.mean(), 2), pct_Ctrl=round(100 * s[s.PD == 0].DA_Neu.mean(), 2),
                     coef=round(f.params.PD, 3), p=f.pvalues.PD))
R = pd.DataFrame(rows); R.to_csv("results/followup/LODO_DA_composition.csv", index=False); print(R.round(4).to_string(index=False))
