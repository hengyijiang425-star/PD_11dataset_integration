# PD 11-dataset snRNA-seq atlas

Re-processes 11 public Parkinson's disease single-nucleus RNA-seq datasets (midbrain/SN, cortex, striatum/basal forebrain) with **one** pipeline: the same QC, one Harmony integration, and one cell-type naming scheme. Every cluster is labelled from a **marker set**, never from a single gene. Two downstream analyses then compare PD and control donors: cell-type composition and pseudobulk differential expression.

> **Status (4 Dec 2026): test run; full-run scripts for Cayuga ready (`cluster/`).** Every step runs end to end on a laptop, but on a subsample: at most 300 nuclei loaded per sample, and 200 per donor from integration onward. All numbers below come from this test run. The full run (~1.5 M nuclei) is planned for the Cayuga cluster.
>
> **No data are in this repository**: no raw or processed counts, Seurat objects or result tables. `data/`, `results/` and `plots/` are git-ignored. The notebooks hold the outputs as they were when the notebooks ran.

## Datasets

| GEO | Region | Paper |
|---|---|---|
| GSE157783 | Midbrain | Smajić 2022 Brain |
| GSE184950 | SN | Wang 2024 |
| GSE243639 | SNpc | Martirosyan 2024 Mol Neurodegener |
| GSE148434 | SN | Lee 2023 Sci Adv |
| GSE253462 | SN + cingulate cortex | Jakubiak 2025 Nat Commun |
| GSE235330 | NBM + NAc + putamen | Pech 2025 eLife |
| GSE178146 | Anterior cingulate cortex | Feleke 2021 Acta Neuropathol |
| GSE161045 | Putamen | Xu 2023 Nat Aging |
| GSE202210 | Prefrontal cortex (BA9) | Zhu 2024 Sci Transl Med |
| GSE193688 | Midbrain/SN (Multiome, RNA part) | Adams 2024 Nat Aging |
| GSE178265 | SNpc (+ caudate) | Kamath 2022 Nat Neurosci |

How to read each dataset is set in `config/datasets.csv`. GSE157783, GSE184950 and GSE243639 are read from the earlier `PD_3dataset_integration` project, which must sit next to this folder.

## Repository layout

```
R/            the pipeline, steps 00–08 (Seurat v5); settings in R/utils.R → SET
analysis/     Python steps after the pipeline (pseudobulk, DE, composition test, figures)
config/       dataset list, marker panels, display names/colours, author-label crosswalk
notebooks/    executed notebooks with outputs: QC, atlas overview, composition, DE
```

## Run order

### 1. Pipeline in R (open `PD_11dataset_integration.Rproj` in RStudio)

```r
source("R/00_install_packages.R")        # installs missing packages (binary only)
source("R/01_download_GEO.R")            # GEO supplementary files -> data/raw/  (Kamath alone is ~5 GB)
source("R/02_inventory_and_metadata.R")  # detects file formats, drafts config/sample_metadata.csv
# >>> check config/sample_metadata.csv by hand: diagnosis, donor, region, age, sex, PMI, enriched, include
source("R/run_all.R")                    # steps 03–08; from the shell: Rscript R/run_all.R 05 to resume at 05
```

| Step | What it does | Main output |
|---|---|---|
| 03 `load_counts` | Reads every sample (h5 / mtx / h5ad / rds / text), converts genes to symbols, saves counts per sample | `data/counts/`, manifest |
| 04 `qc_doublets` | One QC rule for every sample (below) + scDblFinder | `results/04_QC_per_sample.csv` |
| 05 `merge_integrate` | Caps nuclei per **donor**, keeps the genes shared by all datasets (16,345), Harmony on dataset + sample | `results/05_*.rds` |
| 06 `annotate_L1` | Major lineages, each called from a marker panel | `results/06_L1_cluster_annotation.csv` |
| 07 `lineage_subclustering` | Neuron, Microglia/Myeloid, Vascular, Astrocyte: re-integration, sub-clustering, L2 labels; contamination panels; region-plausibility check | `results/07_*` |
| 08 `transfer_and_outputs` | kNN label transfer to every nucleus, `cell_type` from `config/display_names.csv`, final tables and plots | `results/PD11_*`, `plots/08_*` |

**QC (step 04):** genes ≥ 500, UMIs ≥ 1,000, mito < 10 % **and** ≤ sample median + 3 MAD (floor 1 %), genes ≤ sample median + 3 MAD, doublets removed; samples with fewer than 100 nuclei left are dropped.

**Annotation rule (06/07):** a cluster gets a label only if ≥ 2 markers from that panel are detected in ≥ 30 % of its nuclei. Contamination panels flag doublet or ambient-RNA clusters, which are labelled "Unresolved". DA-lineage labels are allowed only in midbrain samples; elsewhere the next-best panel is used. Panels and their literature sources are in `config/marker_panels_v2.csv`.

**Test vs full run** (`SET` in `R/utils.R`):

| Setting | Test (laptop) | Full (cluster) |
|---|---|---|
| `max_cells_per_sample` | 300 | `Inf` |
| `integrate_cells_per_sample` (per donor) | 200 | `Inf` |
| `integration_mode` | `"full"` | `"sketch"` (needs BPCells) |

### 2. Downstream analyses in Python (run from the project root)

```bash
python analysis/01_pseudobulk.py         # counts summed per donor x cell type (sorted libraries + Unresolved excluded)
python analysis/02_pseudobulk_DE.py      # pydeseq2, ~ dataset + condition, per region x cell type
python analysis/03_DE_figures.py         # DE count bars, volcanoes, shared-gene heatmap
python analysis/04_composition_test.py   # PD vs control proportions, empirical logit ~ PD + dataset, BH within region
# follow-up (20 Nov)
python analysis/09_pdgfra_check.py       # CPM of OPC / fibroblast markers per cell type
python analysis/05_DE_covariates.py Oligo cov   # midbrain DE with age, sex, PMI (cov) or without (nocov), same donors
python analysis/06_DA_subtypes.py        # SOX6 / AGTR1 / CALB1 detection in every DA nucleus
python analysis/07_disease_composition.py  # PDD, DLB, LBD, AD vs control composition
python analysis/08_followup_figures.py
# update (2 Dec)
python analysis/12_sex_check.py          # XIST vs Y genes per donor; DDX3Y in oligodendrocytes by sex
python analysis/11_pathway_enrichment.py # GSEA + ORA on the covariate DE (MSigDB v7.5.1 via msigdbr data)
python analysis/10_DA_subclusters.py extract && python analysis/10_DA_subclusters.py cluster 0.5
python analysis/13_dec_figures.py
# update (4 Dec)
python analysis/14_oxphos_ambient.py     # astrocyte OXPHOS vs ambient neuronal RNA and depth
python analysis/15_ddx3y_celltypes.py    # DDX3Y and other Y genes by cell type, male donors
python analysis/16_DE_sex_all_donors.py Oligo      # DESeq2 ~ dataset + sex + condition on all midbrain donors (sex from RNA)
python analysis/17_leave_one_dataset_out.py Oligo ABCC8,IRS2,SLC38A2,DDX3Y
python analysis/18_lodo_composition.py   # leave-one-dataset-out for DA neuron loss
python analysis/19_dec4_figures.py
```

### Full run on Cayuga

`cluster/README_cayuga.md`: environment (`cluster/setup_env.sh`), SLURM job (`cluster/run_full.sbatch`), data transfer. `export PD_RUN=full` switches `R/utils.R` to all nuclei, sketch integration and BPCells; no code edits.

Python packages: pandas, numpy, scipy, statsmodels, matplotlib, adjustText, pydeseq2, rdata (reads the per-sample `.rds` counts).

### 3. Notebooks (outputs saved)

| Notebook | Content |
|---|---|
| `01_QC.ipynb` | Nuclei kept per dataset, dropped samples |
| `02_atlas_overview.ipynb` | Cell-type counts, UMAPs by cell type and dataset, cell-type mix per dataset, agreement with author labels, dataset mixing per cluster, marker dot plots |
| `03_composition_test.ipynb` | PD vs control composition test; midbrain DA neurons per donor |
| `04_pseudobulk_DE.ipynb` | DE summary, volcano plots, top genes, stress-gene caveat |
| `05_followup.ipynb` | PDGFRA check, DE with age/sex/PMI, DA subtypes, other Lewy-body diagnoses |
| `06_dec_update.ipynb` | Sex-label check and DDX3Y, pathway enrichment, DA subclusters |
| `07_dec4_robustness.ipynb` | OXPHOS vs ambient RNA, DDX3Y by cell type, all-donor DE, leave-one-dataset-out |

## Results so far (test run)

- 96,019 nuclei loaded → **67,979 kept** after QC (71 %), 3,023 doublets; 37 small samples dropped.
- **38,895 annotated nuclei**, 209 donors, 14 cell types (DA_Neu, CADPS2_Neu, EN, IN, MSN, Astro, OPC, Oligo, Micro_PVM, Adaptive, Mural, Endo, Fibro, Ependymal), plus 6.7 % Unresolved.
- **99.5 % agreement** with author L1 labels (on the 2,200 nuclei that have author labels).
- Glia mix across datasets (94–100 % of glial nuclei sit in clusters shared by ≥ 8 datasets). Only 50 % of neurons do, which is expected because each region has different neurons.
- **Midbrain DA neurons are lower in PD**: 2.27 % → 0.90 %, lower in 6 of 7 datasets, p = 0.004, FDR = 0.048 (`04_composition_test.py`).
- **Pseudobulk DE** is concentrated in midbrain glia: Oligo 2,179 genes, Micro_PVM 123, Astro 106, OPC 76. Cortex and striatum: 0–3 genes.
- **Follow-up (20 Nov):**
  - *PDGFRA*: fibroblasts express it too (197 vs 347 CPM in OPC), but OLIG2/SOX10/PTPRZ1 (OPC) and COL1A2/DCN/LAMA2 (fibroblast) separate the two cleanly.
  - *DE with age, sex, PMI* (same midbrain donors): DE genes drop (Oligo 1,924 → 555, Micro_PVM 113 → 34, Astro 60 → 33, OPC 28 → 0); fold changes correlate 0.80–0.96. Most heat-shock genes lose significance in microglia and astrocytes, some stay in oligodendrocytes. PMI is the same in PD and control (median 16 h). Robust genes: GPNMB, CALCOCO2, NUPR1 (microglia), PSAT1, SLC7A11 (astrocytes), SLC38A2, IRS2, ABCC8 (oligodendrocytes).
  - *DA subtypes*: AGTR1+ share of DA nuclei 27 % → 8 % in PD (21 donors with ≥ 10 DA nuclei, lower in 3/3 datasets, p = 0.02; with ≥ 5 DA nuclei, 31 donors, p = 0.08). CALB1+ unchanged, as in Kamath 2022.
  - *Other Lewy-body diagnoses*: 4–6 donors per group from single datasets; nothing passes FDR. Cortical microglia up in PD and PDD.
- **Update (2 Dec):**
  - *Sex labels*: RNA sex (XIST vs Y genes) matches metadata in 134/134 donors; 69 donors without metadata sex can be assigned from RNA; GSE235330 channels are pooled (mixed sex). DDX3Y in male midbrain oligodendrocytes is higher in PD in 7/7 datasets (log2FC 1.13, p < 1e-4, n = 72; DDX3X 0.36): a real male PD signal, not a label error.
  - *Pathways* (GSEA on `~ dataset + age + sex + PMI + condition`): astrocytes 71 sets down (oxidative phosphorylation, KEGG Parkinson's disease = mostly OXPHOS genes, selective autophagy, mitophagy); oligodendrocytes 23 sets up (chaperone-mediated folding, HSF1, TAK1/NF-κB, TLR signalling); microglia: MHC-II down (GSEA), macroautophagy genes up (ORA: CALCOCO2, NUPR1, PIK3CA, SNX30); OPC none.
  - *DA subclusters* (1,212 nuclei): clusters follow dataset and sorting; SOX6/AGTR1-rich clusters not different by donor (p = 0.33). The per-nucleus AGTR1 readout stays the main one until the full run.
- **Update (4 Dec), robustness:**
  - *Astrocyte OXPHOS*: score (log2 share of Hallmark OXPHOS counts) lower in PD astrocytes (−0.13, p = 0.035, 68 donors), unchanged after adding neuronal ambient RNA and depth (p = 0.035); ambient neuronal RNA in astrocytes is the same in PD and control (p = 0.95). Not lower in oligodendrocytes or microglia; slightly higher in OPCs.
  - *DDX3Y by cell type (males)*: strongest in oligodendrocytes (log2FC 1.13), same direction in astrocytes (0.63, p = 0.05); UTY, KDM5D, EIF1AY not up, so the effect is gene-specific.
  - *All midbrain donors with RNA sex* (`~ dataset + sex + condition`, up to 51 vs 62 donors): GPNMB, CALCOCO2, PSAT1, SLC7A11, SLC38A2, IRS2, ABCC8, DDX3Y all padj < 0.05; heat-shock genes return without age/PMI.
  - *Leave one dataset out*: DA loss (max p 0.014) and the 9 key genes keep their direction and p < 0.05 with any one of 7 datasets removed (weakest: GPNMB, p = 0.041).

## Open issues / questions

1. **Test scale only.** With ≤ 200 nuclei per donor, many donors have 0–5 DA neurons. The DA_Neu DE result (9 donors) is underpowered. Everything has to be repeated in the full run.
2. **Full run: scripts ready, not yet submitted.** `cluster/` has the environment, SLURM job and guide; still to check on first login: R module name, `scu-cpu` time limit, internet on compute nodes.
3. **DE confounders.** The main DE model is `~ dataset + condition`. Heat-shock genes (DNAJA1, DNAJB6, CHORDC1, PTGES3) go up and CIRBP goes down in every glial type. Adding age, sex and PMI (`05_DE_covariates.py`, donors with all three) removes part of this but not all of it in oligodendrocytes, and PMI does not differ between groups. Next: agonal state / cause of death where available. Sex labels checked (2 Dec): correct; DDX3Y is a male-specific PD signal. Astrocyte OXPHOS decrease checked against ambient neuronal RNA and depth (4 Dec): unchanged; still to check at single-nucleus level.
4. **Sorted libraries.** Neuron-sorted libraries inflate neuron fractions. For now they are excluded only in the composition analysis (metadata `enriched = TRUE`, plus midbrain libraries with > 40 % neurons). The 4 GSE253462 sorted libraries are not yet flagged in `config/sample_metadata.csv`, and the > 40 % rule is not yet part of the R pipeline.
5. **GSE235330** has no donor or region per cell yet, so it is used for annotation only, not for PD vs control.
6. **Striatum** has one dataset with 4 PD vs 4 control donors, which is too few for DE.
7. **Composition numbers vs slides.** The 18 Nov lab-meeting slide gave DA_Neu FDR = 0.034. That came from an earlier version of the test that tested fewer cell types. The script here tests every cell type present in ≥ 10 donors, which gives FDR = 0.048. The direction and p-value are essentially the same.
8. **OPC vs fibroblast (question from lab meeting): checked.** See `05_followup.ipynb`: the other panel markers separate the two cleanly.
9. **Shallow datasets lose most nuclei at QC** (GSE184950 keeps 29 %, GSE178146 44 %). Should these datasets get their own thresholds?
10. **Other diagnoses** (PDD, DLB, LBD, AD in GSE178146, GSE178265 and GSE161045) are integrated but not yet analysed. A Lewy-body spectrum vs control comparison is a possible next step.
11. **Author labels** are available for only a few datasets. More can be added through the `author_meta_*` columns in `config/datasets.csv`.
