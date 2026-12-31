#!/usr/bin/env Rscript
# =============================================================================
# SC12_communication.R  --  cell-cell communication (LIANA)
# =============================================================================
# Which cell types may signal to which, through which ligand -> receptor pairs, and what changes between the
# groups. LIANA (open source) combines several established methods (CellPhoneDB, CellChat-like, NATMI,
# Connectome, SingleCellSignalR) over a curated ligand-receptor resource (consensus of OmniPath, bundled with
# LIANA; mouse: its mouse version). Per group: the consensus ranking. Per sample: the strength of every
# interaction, so the groups are compared with samples as the replicates (paired when the covariates give pairs,
# e.g. donor), never cells. These are predictions from expression, to test experimentally.
#
# Outputs (in <run_dir>/SC12_communication/): interactions_per_group.csv.gz, interactions_per_sample.csv.gz,
# interactions_differential.csv, top_interactions.png, interaction_changes.png, communication_summary.json
# =============================================================================

REPO_ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "scrna/scripts/x"), "..", ".."))
})
source(file.path(REPO_ROOT, "R", "utils.R"))
source(file.path(REPO_ROOT, "scrna", "R", "scrna_utils.R"))
suppressPackageStartupMessages({ library(Seurat); library(Matrix) })

STEP <- "SC12_communication"
started <- Sys.time()
params <- load_scrna_params(step_args()$run_dir)
run_dir <- params$run_dir
out_dir <- step_dir(run_dir, STEP)
log_info("Step SC12: cell-cell communication (LIANA)")
skip <- function(why) {
  log_warn("Not run: ", why)
  write_json_file(list(run = FALSE, reason = why), file.path(out_dir, "communication_summary.json"))
  write_step_provenance(run_dir, STEP, started, params_used = params[c("communication", "lr_resource")], outputs = list.files(out_dir))
  quit(save = "no", status = 0)
}
if (identical(params$communication, "no") || isFALSE(params$communication)) skip("communication: no.")
py <- scrna_python(params)
if (is.null(py)) skip("the scrna Python (LIANA) is not installed: scrna/install/install_scrna.sh, or set scrna_python.")
org <- params$organism %||% "human"
res <- params$lr_resource %||% "auto"
if (!identical(res, "auto") && file.exists(res)) res <- normalizePath(res) else if (identical(res, "auto")) res <- if (identical(org, "mouse")) "mouseconsensus" else if (identical(org, "human")) "consensus" else
  skip(sprintf("organism '%s': LIANA's resources are for human and mouse genes (set lr_resource to use another).", org))
if (!isTRUE(params$de_possible)) log_warn("Fewer than 2 samples per group: interactions are ranked per group, but the groups are not tested.")

obj <- load_sc(run_dir, STEP)
cells_csv <- file.path(out_dir, "cells.csv")
cells <- export_cells_table(obj, params, cells_csv)
counts <- SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")
keep <- Matrix::rowSums(counts > 0) >= 3
mtx <- file.path(out_dir, "counts.mtx")
Matrix::writeMM(counts[keep, , drop = FALSE], mtx)
R.utils::gzip(mtx, overwrite = TRUE)
writeLines(rownames(counts)[keep], file.path(out_dir, "genes.txt"))
pair_by <- if (length(params$covariates)) params$covariates[[1]] else ""
run_python_script(py, "communication.py", c("--counts", shQuote(paste0(mtx, ".gz")), "--genes", shQuote(file.path(out_dir, "genes.txt")),
                  "--cells", shQuote(cells_csv), "--out", shQuote(out_dir), "--resource", res, "--expr_prop", params$lr_min_expr_prop,
                  "--min_cells", params$lr_min_cells, "--control", shQuote(params$reference_level), "--test", shQuote(params$test_level),
                  "--fdr", params$lr_fdr_cutoff, if (nzchar(pair_by)) c("--pair_by", shQuote(pair_by))),
                  file.path(out_dir, "communication_python.log"))
unlink(c(paste0(mtx, ".gz"), file.path(out_dir, "genes.txt"), cells_csv))
s <- read_json_file(file.path(out_dir, "communication_py.json"))
if (!is.null(s$skipped)) { unlink(file.path(out_dir, "communication_py.json")); skip(s$skipped) }
if (!isTRUE(params$de_possible)) { s$significant <- NA; s$note <- "Fewer than 2 samples per group: the differential test is not meaningful." }
write_json_file(c(list(run = TRUE, method = sprintf("LIANA %s rank_aggregate (%s resource), per group and per sample; groups compared with samples as replicates (%s, BH FDR)",
                                                    s$liana, basename(res), s$test)), s),
                file.path(out_dir, "communication_summary.json"))
write_step_provenance(run_dir, STEP, started, params_used = params[c("lr_resource", "lr_min_expr_prop", "lr_min_cells", "lr_fdr_cutoff")],
                      outputs = list.files(out_dir))
log_info(sprintf("Communication: %d interactions tested, %s significant (%s)", s$interactions_tested, s$significant, s$test))
