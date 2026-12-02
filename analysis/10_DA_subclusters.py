# DA neuron sub-clustering (test run). Step "extract": full counts (shared genes) for every DA_Neu nucleus -> results/followup/DA_counts.h5ad
# Step "cluster": normalise, HVGs, PCA, Harmony on dataset, Leiden; marker genes per cluster; PD vs control share per cluster.
# usage (project root): python analysis/10_DA_subclusters.py extract | cluster
import os, re, sys, time, numpy as np, pandas as pd, scipy.sparse as sp
step = sys.argv[1]
if step == "extract":
    import rdata, anndata as ad
    ann = pd.read_csv("results/PD11_final_cell_annotations.csv.gz", low_memory=False); da = ann[ann.cell_type == "DA_Neu"]
    genes = pd.read_csv("results/05_shared_genes.csv").gene.tolist(); gi = {g: i for i, g in enumerate(genes)}
    man = pd.read_csv("data/processed/manifest.csv")
    man["sample_uid"] = man.dataset + "_" + man.sample_key.map(lambda k: re.sub(r"[^A-Za-z0-9._]", ".", k if re.match(r"^[A-Za-z.]", k) else "X" + k))
    man = man[man.sample_uid.isin(set(da.sample_uid))]
    conv = {**rdata.conversion.DEFAULT_CLASS_MAP, "dgCMatrix": lambda obj, attrs: attrs}
    mats, cells = [], []
    for _, r in man.iterrows():
        a = rdata.conversion.convert(rdata.parser.parse_file(r.path), constructor_dict=conv)
        nr, nc = [int(v) for v in a["Dim"]]
        m = sp.csc_matrix((np.asarray(a["x"], float), np.asarray(a["i"], int), np.asarray(a["p"], int)), shape=(nr, nc))
        g = [str(x) for x in a["Dimnames"][0]]; b = [str(x) for x in a["Dimnames"][1]]; pos = {x: i for i, x in enumerate(b)}
        sub = da[da.sample_uid == r.sample_uid]; keep = [(c, pos[c[len(r.sample_uid) + 1:]]) for c in sub.cell if c[len(r.sample_uid) + 1:] in pos]
        if not keep: continue
        sel = [i for i, x in enumerate(g) if x in gi]; rows = np.array([gi[g[i]] for i in sel])
        mm = m[sel, :][:, [j for _, j in keep]].T.tocsr()
        full = sp.csr_matrix((mm.shape[0], len(genes))); full = sp.lil_matrix(full.shape); full[:, rows] = mm; mats.append(full.tocsr())
        cells += [c for c, _ in keep]
    X = sp.vstack(mats).tocsr()
    obs = da.set_index("cell").loc[cells, ["sample_uid", "dataset", "donor", "diagnosis", "region", "enriched"]].astype(str)
    ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes)).write_h5ad("results/followup/DA_counts.h5ad")
    print("saved", X.shape)
else:
    import scanpy as sc, scanpy.external as sce
    a = sc.read_h5ad("results/followup/DA_counts.h5ad"); a.layers["counts"] = a.X.copy()
    sc.pp.filter_genes(a, min_cells=10); sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=2000, batch_key="dataset", flavor="seurat")
    sc.pp.pca(a, n_comps=30, mask_var="highly_variable"); import harmonypy
    Z = np.asarray(harmonypy.run_harmony(a.obsm["X_pca"], a.obs, "dataset", verbose=False).Z_corr)
    a.obsm["X_pca_harmony"] = Z if Z.shape[0] == a.n_obs else Z.T
    sc.pp.neighbors(a, use_rep="X_pca_harmony", n_neighbors=15); sc.tl.umap(a, random_state=0)
    sc.tl.leiden(a, resolution=float(sys.argv[2]) if len(sys.argv) > 2 else 0.5, random_state=0, flavor="igraph", n_iterations=2)
    G = ["SOX6", "AGTR1", "ALDH1A1", "KCNJ6", "CALB1", "CALCR", "CRYM", "GFRA1", "TH", "SLC6A3", "RIT2", "PEX5L", "ZFHX3", "TRPC5", "NXPH1", "VCAN"]
    G = [g for g in G if g in a.var_names]
    det = pd.DataFrame({g: (a[:, g].layers["counts"].toarray().ravel() > 0) for g in G}, index=a.obs_names)
    tab = det.groupby(a.obs.leiden.values).mean().round(2); tab["n"] = a.obs.leiden.value_counts().sort_index()
    tab["datasets"] = a.obs.groupby("leiden").dataset.nunique(); tab["frac_PD"] = a.obs.assign(pd_=a.obs.diagnosis == "PD").groupby("leiden").pd_.mean().round(2)
    print(tab.to_string())
    sc.tl.rank_genes_groups(a, "leiden", method="wilcoxon"); r = sc.get.rank_genes_groups_df(a, None)
    top = r[r.logfoldchanges > 0.5].groupby("group").head(8).groupby("group").names.apply(lambda x: ", ".join(x)); print(top.to_string())
    a.obs.join(pd.DataFrame(a.obsm["X_umap"], index=a.obs_names, columns=["UMAP_1", "UMAP_2"])).to_csv("results/followup/DA_subclusters.csv")
    tab.to_csv("results/followup/DA_subcluster_markers_detection.csv"); r.to_csv("results/followup/DA_subcluster_rank_genes.csv", index=False)
