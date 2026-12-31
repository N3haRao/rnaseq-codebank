#!/usr/bin/env Rscript
# =============================================================================
# SC11_velocity.R  --  RNA velocity (scVelo)
# =============================================================================
# From each cell's spliced and unspliced counts of every gene, scVelo estimates whether the gene is being switched
# on (more unspliced than its steady state predicts: positive velocity) or off (negative), and from all genes
# together the direction each cell is moving in: arrows on the study's UMAP, and a pseudotime along them.
# Needs spliced / unspliced counts: from step SC00 (STARsolo Velocyto, when the run started from FASTQ), or
# velocyto_dir (one STARsolo Velocyto folder per sample). Skipped (with the reason) otherwise. Uses the scrna
# Python (scVelo); the cells, cell types, embedding (Harmony / PCA) and UMAP come from SC07.
# Velocity describes the cells of a study; it does not compare the groups. Differences in pseudotime between
# groups are given per sample (pseudotime_per_sample.csv), descriptive only.
#
# Outputs (in <run_dir>/SC11_velocity/): velocity_stream_cell_types.png, velocity_stream_groups.png,
# velocity_pseudotime.png, velocity_per_gene_and_cell_type.csv, top_velocity_genes.csv, cells_velocity.csv.gz,
# pseudotime_per_sample.csv, spliced_unspliced_per_sample.csv, velocity_summary.json
# =============================================================================

REPO_ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "scrna/scripts/x"), "..", ".."))
})
source(file.path(REPO_ROOT, "R", "utils.R"))
source(file.path(REPO_ROOT, "scrna", "R", "scrna_utils.R"))
suppressPackageStartupMessages(library(Seurat))

STEP <- "SC11_velocity"
started <- Sys.time()
params <- load_scrna_params(step_args()$run_dir)
run_dir <- params$run_dir
out_dir <- step_dir(run_dir, STEP)
log_info("Step SC11: RNA velocity (scVelo)")

skip <- function(why) {
  log_warn("Not run: ", why)
  write_json_file(list(run = FALSE, reason = why), file.path(out_dir, "velocity_summary.json"))
  write_step_provenance(run_dir, STEP, started, params_used = params[c("velocity", "velocity_mode")], outputs = list.files(out_dir))
  quit(save = "no", status = 0)
}
if (identical(params$velocity, "no") || isFALSE(params$velocity)) skip("velocity: no.")
vdir <- params$velocyto_dir
if (is.null(vdir)) {
  rs <- read_json_file(file.path(run_dir, "SC00_reads", "reads_summary.json"))
  if (!is.null(rs)) {
    vdir <- file.path(out_dir, "velocyto_input"); dir.create(vdir, showWarnings = FALSE)
    for (s in rs$samples) {
      src <- file.path(run_dir, "SC00_reads", s, "Solo.out", "Velocyto", "filtered")
      if (dir.exists(src)) { unlink(file.path(vdir, s)); file.symlink(normalizePath(src), file.path(vdir, s)) }
    }
  }
}
if (is.null(vdir)) skip("no spliced / unspliced counts: start the run from FASTQ files (fastq_dir), or give velocyto_dir.")
py <- scrna_python(params)
if (is.null(py)) skip("the scrna Python (scVelo) is not installed: scrna/install/install_scrna.sh, or set scrna_python.")

obj <- load_sc(run_dir, STEP)
cells_csv <- file.path(out_dir, "cells_for_velocity.csv")
export_cells_table(obj, params, cells_csv)
run_python_script(py, "velocity.py", c("--cells", shQuote(cells_csv), "--velocyto", shQuote(vdir), "--out", shQuote(out_dir),
                                       "--mode", params$velocity_mode %||% "stochastic", "--n_top_genes", params$velocity_n_top_genes,
                                       "--min_shared_counts", params$velocity_min_shared_counts, "--seed", params$seed),
                  file.path(out_dir, "velocity_python.log"))
unlink(cells_csv)
py_sum <- read_json_file(file.path(out_dir, "velocity_py.json"))
qc <- utils::read.csv(file.path(out_dir, "spliced_unspliced_per_sample.csv"))
flags <- list()
low <- qc$sample[qc$unspliced_fraction < 0.05]
if (length(low)) flags[[1]] <- sprintf("Few unspliced reads in %s (< 5%%): velocity is unreliable there.", paste(low, collapse = ", "))
if (isTRUE(py_sum$mean_confidence < 0.5)) flags[[length(flags) + 1]] <- sprintf(
  "Low velocity confidence (mean %.2f): neighbouring cells point in different directions; read the arrows with care.", py_sum$mean_confidence)
for (f in flags) log_warn(f)
write_json_file(c(list(run = TRUE, method = sprintf("scVelo %s, %s model, on the study's embedding and UMAP", py_sum$scvelo, py_sum$mode),
                       spliced_unspliced = qc, flags = flags), py_sum),
                file.path(out_dir, "velocity_summary.json"))
write_step_provenance(run_dir, STEP, started, params_used = params[c("velocity_mode", "velocity_n_top_genes", "velocity_min_shared_counts")],
                      outputs = list.files(out_dir))
log_info(sprintf("Velocity: %d cells, %d velocity genes, unspliced fraction %.2f, mean confidence %.2f",
                 py_sum$cells, py_sum$velocity_genes, py_sum$unspliced_fraction, py_sum$mean_confidence))
