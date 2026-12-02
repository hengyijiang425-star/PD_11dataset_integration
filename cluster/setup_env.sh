#!/bin/bash
# One-time software setup on Cayuga (run on a login node, ~30-60 min). Creates a conda env "pd11" with R + Seurat v5 + BPCells.
set -euo pipefail
if [ ! -d "$HOME/miniforge3" ]; then
  curl -L -o /tmp/mf.sh https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
  bash /tmp/mf.sh -b -p "$HOME/miniforge3"
fi
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda create -y -n pd11 -c conda-forge -c bioconda r-base=4.4 r-seurat r-harmony r-remotes r-data.table r-ggplot2 r-matrix \
  bioconductor-scdblfinder bioconductor-rhdf5 bioconductor-singlecellexperiment hdf5 pkg-config
conda activate pd11
Rscript -e 'remotes::install_github("bnprks/BPCells/r", upgrade = "never")'
Rscript -e 'remotes::install_github("immunogenomics/presto", upgrade = "never")'
Rscript R/00_install_packages.R          # installs anything else the pipeline needs
Rscript -e 'stopifnot(requireNamespace("BPCells"), requireNamespace("Seurat"), requireNamespace("scDblFinder")); cat("env OK\n")'
