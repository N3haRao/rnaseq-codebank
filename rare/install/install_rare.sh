#!/usr/bin/env bash
# =============================================================================
# rare/install/install_rare.sh  --  R for the rare-disease module (once per server)
# =============================================================================
# Makes a conda environment at $COPILOT_HOME/envs/rare (or the folder given as $1) with R, OUTRIDER, FRASER and
# the code bank's own packages. The module is run with its Rscript:
#   $COPILOT_HOME/envs/rare/bin/Rscript rare/scripts/run_rare.R ...
# All packages are open source (OUTRIDER MIT, FRASER MIT, DESeq2 LGPL-3). About 10 minutes and 3 GB.
#
#   rare/install/install_rare.sh                 # -> $COPILOT_HOME/envs/rare
#   rare/install/install_rare.sh /path/to/env
# =============================================================================
set -euo pipefail
COPILOT_HOME=${COPILOT_HOME:-$HOME/rnaseq-copilot}
ENV=${1:-$COPILOT_HOME/envs/rare}
SPECS=(r-base=4.4 bioconductor-outrider bioconductor-fraser bioconductor-deseq2 bioconductor-genomicranges
       r-optparse r-yaml r-jsonlite r-data.table r-ggplot2)
CHECK='for (p in c("OUTRIDER","FRASER","DESeq2","GenomicRanges","optparse","yaml","data.table","ggplot2")) if (!requireNamespace(p, quietly = TRUE)) stop("missing: ", p); cat("ok\n")'
MM=""
for c in micromamba mamba conda; do command -v $c >/dev/null 2>&1 && { MM=$c; break; }; done
if [ -z "$MM" ]; then
  echo "Getting micromamba ..."
  mkdir -p "$COPILOT_HOME/bin"
  curl -sL https://github.com/mamba-org/micromamba-releases/releases/latest/download/micromamba-linux-64 -o "$COPILOT_HOME/bin/micromamba"
  chmod +x "$COPILOT_HOME/bin/micromamba"; MM="$COPILOT_HOME/bin/micromamba"
fi
export MAMBA_ROOT_PREFIX=${MAMBA_ROOT_PREFIX:-$COPILOT_HOME/mamba}
echo "Creating $ENV with $MM ..."
"$MM" create -y -p "$ENV" -c conda-forge -c bioconda "${SPECS[@]}"
"$ENV/bin/Rscript" -e "$CHECK"
echo "Done. Test it:  $ENV/bin/Rscript rare/tests/run_rare_tests.R"
