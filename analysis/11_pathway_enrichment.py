"""Pathway enrichment of midbrain glia DE from 05_DE_covariates.py (model ~ dataset + age + sex + PMI + condition).
GSEA pre-ranked on the DESeq2 Wald statistic (1,000 permutations) + over-representation (hypergeometric, BH) of padj < 0.05 genes.
Gene sets: MSigDB v7.5.1 Hallmark, GO:BP, KEGG, Reactome, read from the msigdbr 7.5.1 data file (CRAN mirror on GitHub).
usage (project root): python analysis/11_pathway_enrichment.py
"""
import os, urllib.request, numpy as np, pandas as pd, gseapy as gp, rdata
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests
OUT = "results/followup/pathways"; os.makedirs(OUT, exist_ok=True)
GMT = "results/followup/msigdb_v7.5.1_H_GOBP_KEGG_REACTOME.gmt"
if not os.path.exists(GMT):
    rda = "results/followup/msigdbr_7.5.1_sysdata.rda"
    if not os.path.exists(rda):
        urllib.request.urlretrieve("https://raw.githubusercontent.com/cran/msigdbr/7.5.1/R/sysdata.rda", rda)
    d = rdata.conversion.convert(rdata.parser.parse_file(rda))
    gs, gg, g = (d[k].astype(str) for k in ["msigdbr_genesets", "msigdbr_geneset_genes", "msigdbr_genes"])
    sel = gs[(gs.gs_cat == "H") | ((gs.gs_cat == "C5") & (gs.gs_subcat == "GO:BP")) | ((gs.gs_cat == "C2") & gs.gs_subcat.isin(["CP:KEGG", "CP:REACTOME"]))]
    m = gg[gg.gs_id.isin(sel.gs_id)].merge(g[["gene_id", "human_gene_symbol"]], on="gene_id").merge(sel[["gs_id", "gs_name", "gs_cat", "gs_subcat"]], on="gs_id")
    with open(GMT, "w") as f:
        for (n, c, sc), x in m.groupby(["gs_name", "gs_cat", "gs_subcat"]):
            f.write(n + "\t" + (sc if sc not in ("", "nan", "NA") else c) + "\t" + "\t".join(sorted(set(x.human_gene_symbol))) + "\n")
sets, cat = {}, {}
for l in open(GMT):
    p = l.rstrip("\n").split("\t"); sets[p[0]] = set(p[2:]); cat[p[0]] = p[1]
rows = []
for ct in ["Micro_PVM", "Astro", "Oligo", "OPC"]:
    d = pd.read_csv(f"results/followup/DE_cov_Midbrain_{ct}_cov.csv").dropna(subset=["stat"])
    bg = set(d.gene); rnk = d[["gene", "stat"]].sort_values("stat", ascending=False)
    S = {k: sorted(v & bg) for k, v in sets.items() if 15 <= len(v & bg) <= 500}
    pre = gp.prerank(rnk=rnk, gene_sets=S, permutation_num=1000, min_size=15, max_size=500, seed=0, threads=4, outdir=None, verbose=False)
    r = pre.res2d.copy(); r["cell_type"] = ct; r["category"] = r.Term.map(cat); r.to_csv(f"{OUT}/GSEA_{ct}.csv", index=False)
    for direction, sig in [("up", d[(d.padj < .05) & (d.log2FoldChange > 0)].gene), ("down", d[(d.padj < .05) & (d.log2FoldChange < 0)].gene)]:
        sig = set(sig)
        if len(sig) < 5: continue
        res = [dict(cell_type=ct, direction=direction, term=k, category=cat[k], overlap=len(sig & set(v)), set_size=len(v), list_size=len(sig),
                    p=hypergeom.sf(len(sig & set(v)) - 1, len(bg), len(v), len(sig)), genes=", ".join(sorted(sig & set(v))))
               for k, v in S.items() if len(sig & set(v)) >= 2]
        res = pd.DataFrame(res)
        if len(res): res["padj"] = multipletests(res.p, method="fdr_bh")[1]; rows.append(res)
    print(ct, "done", flush=True)
pd.concat(rows).sort_values("p").to_csv(f"{OUT}/ORA_all.csv", index=False)
