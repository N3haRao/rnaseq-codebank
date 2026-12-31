#!/usr/bin/env bash
# =============================================================================
# scrna/install/install_scrna.sh  --  R for the single-cell module (once per server)
# =============================================================================
# Makes a conda environment at $COPILOT_HOME/envs/scrna (or the folder given as $1) with R, Seurat, scDblFinder,
# harmony, SingleR, ExperimentHub, speckle, the code bank's own packages (DESeq2, apeglm, ...), and for the steps
# added in v0.11.0: STAR + samtools (raw reads, SC00), edgeR, Rsamtools, GenomicAlignments, rtracklayer (splicing and
# poly(A) sites, SC13-SC14), nnls and MOFA2 (integration, SC15). A second, small environment next to it,
# $COPILOT_HOME/envs/scpy, holds the Python steps' packages: scanpy, scVelo (SC11), LIANA (SC12), mofapy2 (SC15).
# The module is run with its Rscript:
#   $COPILOT_HOME/envs/scrna/bin/Rscript scrna/scripts/run_scrna.R ...
# and scripts/release.sh tests the module with it.
#
# The cell-type references (celldex) are downloaded by the module from Bioconductor's ExperimentHub the first
# time they are used and kept in $COPILOT_HOME/cache/experimenthub (hosts: bioconductor.org,
# experimenthub.bioconductor.org and the storage it redirects to). Offline: annotation_reference: file.
# All packages are open source (Seurat MIT, scDblFinder GPL-3, harmony GPL-3, SingleR GPL-3, speckle GPL-3,
# STAR MIT, edgeR GPL, MOFA2 LGPL-3, scVelo BSD-3, LIANA GPL-3, mofapy2 LGPL-3).
#
# Uses micromamba: the one inside the site image (rnaseq-copilot.sif) if there is one, else micromamba / mamba /
# conda on the PATH. About 25 minutes and 6 GB (both environments).
#
#   scrna/install/install_scrna.sh                 # -> $COPILOT_HOME/envs/scrna
#   scrna/install/install_scrna.sh /path/to/env
# =============================================================================
set -euo pipefail
COPILOT_HOME=${COPILOT_HOME:-$HOME/rnaseq-copilot}
ENV=${1:-$COPILOT_HOME/envs/scrna}
SPECS=(r-base=4.5 r-seurat=5 bioconductor-scdblfinder r-harmony bioconductor-singler bioconductor-experimenthub
       bioconductor-speckle bioconductor-singlecellexperiment bioconductor-scuttle bioconductor-glmgampoi r-hdf5r r-r.utils
       bioconductor-deseq2 bioconductor-apeglm r-ashr bioconductor-fgsea r-msigdbr
       bioconductor-org.hs.eg.db bioconductor-org.mm.eg.db
       r-optparse r-yaml r-jsonlite r-data.table r-ggplot2 r-ggrepel r-pheatmap r-rmarkdown r-knitr pandoc
       star samtools bioconductor-edger bioconductor-limma bioconductor-rsamtools bioconductor-genomicalignments
       bioconductor-rtracklayer r-nnls bioconductor-mofa2 r-reticulate)
PYENV=$(dirname "$ENV")/scpy
PYSPECS=(python=3.11 scanpy scvelo anndata pandas numpy scipy matplotlib pip)
PYPIP=(liana mofapy2)
CHECK='for (p in c("Seurat","scDblFinder","harmony","SingleR","ExperimentHub","speckle","DESeq2","optparse","org.Hs.eg.db","edgeR","Rsamtools","GenomicAlignments","rtracklayer","nnls","MOFA2")) if (!requireNamespace(p, quietly = TRUE)) stop("missing: ", p); cat("ok\n")'
PYCHECK='import scanpy, scvelo, liana, mofapy2; print("ok")'

mkdir -p "$(dirname "$ENV")"
# conda-like tool: the site image's micromamba, else micromamba / mamba / conda on the PATH
create() {   # create <prefix> <specs...>
  local prefix=$1; shift
  if [ -f "$COPILOT_HOME/rnaseq-copilot.sif" ] && { command -v apptainer >/dev/null || command -v singularity >/dev/null; }; then
    local A; A=$(command -v apptainer || command -v singularity)
    "$A" exec --bind "$(dirname "$prefix")" "$COPILOT_HOME/rnaseq-copilot.sif" micromamba create -y \
      -r "$(dirname "$prefix")/.mamba" -p "$prefix" -c conda-forge -c bioconda "$@"
  elif command -v micromamba >/dev/null; then micromamba create -y -p "$prefix" -c conda-forge -c bioconda "$@"
  elif command -v mamba >/dev/null; then mamba create -y -p "$prefix" -c conda-forge -c bioconda "$@"
  elif command -v conda >/dev/null; then conda create -y -p "$prefix" -c conda-forge -c bioconda "$@"
  else echo "No micromamba, mamba or conda found (and no site image)." >&2; exit 1
  fi
}
# the Python environment (scVelo, LIANA, mofapy2): made or completed whatever the state of the R one
if [ -x "$PYENV/bin/python" ] && "$PYENV/bin/python" -c "$PYCHECK" >/dev/null 2>&1; then
  echo "The scrna Python is already installed in $PYENV"
else
  [ -x "$PYENV/bin/python" ] || { echo "Installing the scrna Python into $PYENV ..."; create "$PYENV" "${PYSPECS[@]}"; }
  "$PYENV/bin/pip" install --quiet "${PYPIP[@]}"
  "$PYENV/bin/python" -c "$PYCHECK"
fi
if [ -x "$ENV/bin/Rscript" ] && "$ENV/bin/Rscript" -e "$CHECK" >/dev/null 2>&1; then echo "The scrna R is already installed in $ENV"; exit 0; fi
if [ -x "$ENV/bin/Rscript" ]; then                     # an environment from before v0.11.0: add the new packages
  echo "Adding the v0.11.0 packages to $ENV ..."
  if command -v micromamba >/dev/null; then micromamba install -y -p "$ENV" -c conda-forge -c bioconda "${SPECS[@]}"
  elif command -v mamba >/dev/null; then mamba install -y -p "$ENV" -c conda-forge -c bioconda "${SPECS[@]}"
  elif command -v conda >/dev/null; then conda install -y -p "$ENV" -c conda-forge -c bioconda "${SPECS[@]}"
  else rm -rf "$ENV"; fi
  if "$ENV/bin/Rscript" -e "$CHECK" >/dev/null 2>&1; then echo "scrna R updated: $ENV/bin/Rscript"; exit 0; fi
  echo "Could not update $ENV in place; making it again ..."; rm -rf "$ENV"
fi
echo "Installing the scrna R into $ENV ..."
create "$ENV" "${SPECS[@]}"
rm -rf "$(dirname "$ENV")/.mamba/pkgs"
"$ENV/bin/Rscript" -e "$CHECK"
echo "scrna R installed: $ENV/bin/Rscript   (Python steps: $PYENV/bin/python)"
echo "Test the module:  $ENV/bin/Rscript scrna/tests/run_scrna_tests.R   (from the code bank folder; SCRNA_TEST_KANG=1 adds Kang 2018)"
