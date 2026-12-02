#!/usr/bin/env Rscript
# =============================================================================
# SC03_doublets.R  --  find (and remove) doublets
# =============================================================================
# scDblFinder, run on each sample separately (doublets form within one 10x lane):
# it simulates doublets from the sample's own clusters and scores every cell by how
# much it resembles them. The expected doublet rate grows with the number of cells
# loaded (about 1% per 1,000 cells), which scDblFinder takes into account.
# remove_doublets = true removes the cells it calls doublets.
#
# Outputs (in <run_dir>/SC03_doublets/): doublets_per_sample.csv, doublet_summary.json,
# doublet_rates.png, sc.rds
# =============================================================================

REPO_ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "scrna/scripts/x"), "..", ".."))
})
source(file.path(REPO_ROOT, "R", "utils.R"))
source(file.path(REPO_ROOT, "scrna", "R", "scrna_utils.R"))
suppressPackageStartupMessages({ library(Seurat); library(ggplot2) })

STEP <- "SC03_doublets"
started <- Sys.time()
params <- load_scrna_params(step_args()$run_dir)
run_dir <- params$run_dir
out_dir <- step_dir(run_dir, STEP)
obj <- load_sc(run_dir, STEP)
set.seed(params$seed)

if (params$doublet_method == "none") {
  log_info("Step SC03: doublet detection switched off (doublet_method: none).")
  obj$doublet_class <- "not tested"; obj$doublet_score <- NA_real_
  write_json_file(list(method = "none", n_doublets = 0, removed = FALSE), file.path(out_dir, "doublet_summary.json"))
} else {
  suppressPackageStartupMessages({ library(scDblFinder); library(SingleCellExperiment); library(BiocParallel) })
  log_info("Step SC03: doublets with scDblFinder ", as.character(packageVersion("scDblFinder")), ", per sample")
  counts <- SeuratObject::LayerData(obj, layer = "counts")
  cls <- setNames(rep("singlet", ncol(obj)), colnames(obj)); score <- setNames(rep(NA_real_, ncol(obj)), colnames(obj))
  notes <- list()
  for (s in unique(obj$sample)) {
    cells <- colnames(obj)[obj$sample == s]
    if (length(cells) < 100) { notes[[s]] <- sprintf("%s: %d cells, too few to test (kept as singlets).", s, length(cells)); log_warn(notes[[s]]); next }
    sce <- SingleCellExperiment(list(counts = counts[, cells, drop = FALSE]))
    r <- tryCatch(scDblFinder(sce, BPPARAM = SerialParam(RNGseed = params$seed), verbose = FALSE), error = function(e) e)
    if (inherits(r, "error")) { notes[[s]] <- sprintf("%s: scDblFinder failed (%s); kept as singlets.", s, conditionMessage(r)); log_warn(notes[[s]]); next }
    cls[cells] <- as.character(r$scDblFinder.class); score[cells] <- r$scDblFinder.score
  }
  obj$doublet_class <- unname(cls); obj$doublet_score <- unname(score)
  per <- do.call(rbind, lapply(split(obj$doublet_class, obj$sample), function(v)
    data.frame(cells = length(v), doublets = sum(v == "doublet"), doublet_rate = round(mean(v == "doublet"), 4),
               expected_rate = round(0.01 * length(v) / 1000, 4))))
  per <- cbind(sample_id = rownames(per), per)
  write_table(per, file.path(out_dir, "doublets_per_sample.csv"))
  p <- ggplot(per, aes(sample_id, 100 * doublet_rate)) + geom_col(fill = "#CC79A7") +
    geom_point(aes(y = 100 * expected_rate), shape = 95, size = 9) + theme_codebank(11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) + labs(x = NULL, y = "% doublets", title = "Doublets per sample (bar: called; line: about 1% per 1,000 cells)")
  save_plot(p, file.path(out_dir, "doublet_rates.png"), width = max(6, 0.5 * nrow(per) + 3), height = 4.5)
  n_d <- sum(obj$doublet_class == "doublet")
  write_json_file(list(method = sprintf("scDblFinder %s, per sample", as.character(packageVersion("scDblFinder"))),
                       n_cells = ncol(obj), n_doublets = n_d, doublet_rate = round(n_d / ncol(obj), 4),
                       removed = isTRUE(params$remove_doublets), notes = unname(notes)), file.path(out_dir, "doublet_summary.json"))
  if (isTRUE(params$remove_doublets) && n_d > 0) obj <- subset(obj, cells = colnames(obj)[obj$doublet_class != "doublet"])
  log_info(sprintf("%d doublets (%.1f%%)%s.", n_d, 100 * n_d / length(cls), if (isTRUE(params$remove_doublets)) ", removed" else ", kept (remove_doublets: false)"))
}
save_sc(obj, run_dir, STEP)
write_step_provenance(run_dir, STEP, started, params_used = params[c("doublet_method", "remove_doublets", "seed")],
                      packages = c("Seurat", "scDblFinder"), outputs = list.files(out_dir))
log_info("Step SC03 done.")
