# Full run on Cayuga

The laptop test run used ≤ 300 nuclei per sample. The full run (~1.5 M nuclei) needs a large-memory node and BPCells (on-disk counts). Nothing in the R code has to be edited: `export PD_RUN=full` (set inside `run_full.sbatch`) switches `R/utils.R` to all nuclei, `integration_mode = "sketch"` and BPCells.

Cluster facts (from the Cayuga welcome email): login `cayuga-login1.cac.cornell.edu` (Weill/Cornell VPN + SSH key from the CAC portal), CPU nodes with 768 GB RAM on partition `scu-cpu`, scratch at `/athena/cayuga_0096/scratch/<cwid>`. Help: scu@med.cornell.edu.

## 1. Log in and look around (5 min)

```bash
ssh <cwid>@cayuga-login1.cac.cornell.edu
sinfo -s                                   # partitions and time limits
module avail R                             # is there an R ≥ 4.3 module?
ls /athena/cayuga_0096/scratch/            # your scratch folder
```

## 2. Put the project on scratch (data are NOT in the repo)

```bash
cd /athena/cayuga_0096/scratch/<cwid>
git clone https://github.com/hengyijiang425-star/PD_11dataset_integration.git
```

The three datasets of the old project are read from `../PD_3dataset_integration/` (see `config/datasets.csv`). Copy those three files from the Mac, keeping the same relative layout (run on the Mac, VPN on):

```bash
cd ~/Desktop
rsync -avR PD_3dataset_integration/results/harmonized/GSE157783_symbol.rds \
           PD_3dataset_integration/GSE184950/GSE184950_RAW.tar \
           PD_3dataset_integration/results/full_dataset/GSE243639_full_29samples_clinical.rds \
           <cwid>@cayuga-login1.cac.cornell.edu:/athena/cayuga_0096/scratch/<cwid>/
rsync -av PD_11dataset_integration/config/sample_metadata.csv \
          <cwid>@cayuga-login1.cac.cornell.edu:/athena/cayuga_0096/scratch/<cwid>/PD_11dataset_integration/config/
```

The eight GEO datasets are downloaded again on the cluster (faster than copying 56 GB).

## 3. Software (once)

Either use the cluster's R module (if `module avail R` shows R ≥ 4.3 and you can install packages into your home), or build the conda env:

```bash
cd /athena/cayuga_0096/scratch/<cwid>/PD_11dataset_integration
bash cluster/setup_env.sh            # creates conda env "pd11": R 4.4, Seurat v5, Harmony, scDblFinder, BPCells, presto
```

## 4. Download and unpack (on a login node or a short interactive job)

```bash
conda activate pd11
Rscript R/01_download_GEO.R          # ~50 GB; resumable
Rscript R/02_inventory_and_metadata.R   # unpacks; keeps your checked config/sample_metadata.csv
```

## 5. Submit the full run

```bash
sbatch cluster/run_full.sbatch       # steps 03-08
squeue -u $USER                      # watch it
tail -f logs/pd11_full_<jobid>.out
sbatch cluster/run_full.sbatch 05    # resume from a step if a job stops
```

Request: 16 cores, 600 GB RAM, 3 days (`run_full.sbatch`). Adjust `--time` to the partition limit shown by `sinfo`.

## 6. After the run

Copy back only the small outputs (tables, plots), not the counts:

```bash
rsync -av <cwid>@cayuga-login1.cac.cornell.edu:/athena/cayuga_0096/scratch/<cwid>/PD_11dataset_integration/{results/*.csv,results/*.csv.gz,plots} ~/Desktop/PD_11dataset_integration_full/
```

Then re-run the Python analyses (`analysis/01`–`11`) on the full annotations.

## Unknowns to check on first login
- exact R module name and version (`module avail R`)
- `scu-cpu` time limit (`sinfo`)
- whether compute nodes can reach the internet (downloads are done on the login node to be safe)
