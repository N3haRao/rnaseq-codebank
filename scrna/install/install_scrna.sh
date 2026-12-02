#!/usr/bin/env bash
# =============================================================================
# scrna/install/install_scrna.sh  --  R for the single-cell module (once per server)
# =============================================================================
# Makes a conda environment at $COPILOT_HOME/envs/scrna (or the folder given as $1) with R, Seurat, scDblFinder,
# harmony, SingleR, ExperimentHub, speckle and the code bank's own packages (DESeq2, apeglm, ...). The module is
# run with its Rscript:
#   $COPILOT_HOME/envs/scrna/bin/Rscript scrna/scripts/run_scrna.R ...
# and scripts/release.sh tests the module with it.
#
# The cell-type references (celldex) are downloaded by the module from Bioconductor's ExperimentHub the first
# time they are used and kept in $COPILOT_HOME/cache/experimenthub (hosts: bioconductor.org,
# experimenthub.bioconductor.org and the storage it redirects to). Offline: annotation_reference: file.
# All packages are open source (Seurat MIT, scDblFinder GPL-3, harmony GPL-3, SingleR GPL-3, speckle GPL-3).
#
# Uses micromamba: the one inside the site image (rnaseq-copilot.sif) if there is one, else micromamba / mamba /
# conda on the PATH. About 15 minutes and 4 GB.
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
       r-optparse r-yaml r-jsonlite r-data.table r-ggplot2 r-ggrepel r-pheatmap r-rmarkdown r-knitr pandoc)
CHECK='for (p in c("Seurat","scDblFinder","harmony","SingleR","ExperimentHub","speckle","DESeq2","optparse","org.Hs.eg.db")) if (!requireNamespace(p, quietly = TRUE)) stop("missing: ", p); cat("ok\n")'

if [ -x "$ENV/bin/Rscript" ] && "$ENV/bin/Rscript" -e "$CHECK" >/dev/null 2>&1; then echo "The scrna R is already installed in $ENV"; exit 0; fi
mkdir -p "$(dirname "$ENV")"
if [ -f "$COPILOT_HOME/rnaseq-copilot.sif" ] && { command -v apptainer >/dev/null || command -v singularity >/dev/null; }; then
  A=$(command -v apptainer || command -v singularity)
  echo "Installing the scrna R into $ENV with the site image's micromamba ..."
  "$A" exec --bind "$(dirname "$ENV")" "$COPILOT_HOME/rnaseq-copilot.sif" micromamba create -y \
    -r "$(dirname "$ENV")/.mamba" -p "$ENV" -c conda-forge -c bioconda "${SPECS[@]}"
elif command -v micromamba >/dev/null; then
  micromamba create -y -p "$ENV" -c conda-forge -c bioconda "${SPECS[@]}"
elif command -v mamba >/dev/null; then
  mamba create -y -p "$ENV" -c conda-forge -c bioconda "${SPECS[@]}"
elif command -v conda >/dev/null; then
  conda create -y -p "$ENV" -c conda-forge -c bioconda "${SPECS[@]}"
else
  echo "No micromamba, mamba or conda found (and no site image)." >&2; exit 1
fi
rm -rf "$(dirname "$ENV")/.mamba/pkgs"
"$ENV/bin/Rscript" -e "$CHECK"
echo "scrna R installed: $ENV/bin/Rscript"
echo "Test the module:  $ENV/bin/Rscript scrna/tests/run_scrna_tests.R   (from the code bank folder; SCRNA_TEST_KANG=1 adds Kang 2018)"
