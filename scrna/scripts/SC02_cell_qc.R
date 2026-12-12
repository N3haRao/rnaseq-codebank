#!/usr/bin/env Rscript
# =============================================================================
# SC02_cell_qc.R  --  remove low-quality cells
# =============================================================================
# Per cell: UMIs (nCount_RNA), genes detected (nFeature_RNA), % mitochondrial UMIs.
# qc_method = mad: limits per sample from that sample's own distribution, on the log
# scale for UMIs and genes (median - qc_nmads MADs below; an upper limit for genes
# against doublets / multiplets) and median + qc_nmads MADs for % mitochondrial;
# never looser than the fixed limits (min_genes, min_counts, max_genes, max_mito_pct).
# qc_method = fixed: the fixed limits only.
#
# Flags samples (qc_summary.json, the same format as the main pipeline's 02_qc):
#   few_cells        fewer than min_cells_per_sample cells after QC
#   high_removal     more than max_removed_fraction of its cells removed
#   high_mito        median % mitochondrial above 10 (stressed or dying cells)
# These flags are the code bank's findings; the site's assistant may explain them, not add to them.
#
# Outputs (in <run_dir>/SC02_cell_qc/): qc_thresholds.csv, qc_per_sample.csv, qc_summary.json,
# qc_violins.png, qc_scatter.png, sc.rds
# =============================================================================

REPO_ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "scrna/scripts/x"), "..", ".."))
})
source(file.path(REPO_ROOT, "R", "utils.R"))
source(file.path(REPO_ROOT, "scrna", "R", "scrna_utils.R"))
suppressPackageStartupMessages({ library(Seurat); library(ggplot2) })

STEP <- "SC02_cell_qc"
started <- Sys.time()
params <- load_scrna_params(step_args()$run_dir)
run_dir <- params$run_dir
out_dir <- step_dir(run_dir, STEP)
obj <- load_sc(run_dir, STEP)
log_info(sprintf("Step SC02: cell QC (%s) on %d cells", params$qc_method, ncol(obj)))

mito <- params$mito_pattern
obj[["percent_mt"]] <- if (!is.null(mito)) PercentageFeatureSet(obj, pattern = mito) else 0
md <- obj[[]]
nm <- as.numeric(params$qc_nmads)
mad_low <- function(x) { lx <- log10(pmax(x, 1)); 10^(median(lx) - nm * mad(lx)) }
mad_high <- function(x) { lx <- log10(pmax(x, 1)); 10^(median(lx) + nm * mad(lx)) }

th <- do.call(rbind, lapply(split(md, md$sample), function(d) {
  s <- d$sample[1]
  if (params$qc_method == "mad") {
    data.frame(sample_id = s,
               min_counts = max(params$min_counts, floor(mad_low(d$nCount_RNA))),
               min_genes = max(params$min_genes, floor(mad_low(d$nFeature_RNA))),
               max_genes = min(params$max_genes %||% Inf, ceiling(mad_high(d$nFeature_RNA))),
               max_mito_pct = if (is.null(mito)) Inf else min(params$max_mito_pct, round(median(d$percent_mt) + nm * mad(d$percent_mt), 2)))
  } else {
    data.frame(sample_id = s, min_counts = params$min_counts, min_genes = params$min_genes,
               max_genes = params$max_genes %||% Inf, max_mito_pct = if (is.null(mito)) Inf else params$max_mito_pct)
  }
}))
t_cell <- th[match(md$sample, th$sample_id), ]
fail_counts <- md$nCount_RNA < t_cell$min_counts
fail_genes <- md$nFeature_RNA < t_cell$min_genes
fail_high <- md$nFeature_RNA > t_cell$max_genes
fail_mito <- md$percent_mt > t_cell$max_mito_pct
keep <- !(fail_counts | fail_genes | fail_high | fail_mito)
obj$qc_pass <- keep
# every cell's QC numbers and why it was removed, for the interactive QC plots (v0.9.0)
why <- ifelse(keep, "", trimws(paste(ifelse(fail_counts, "few UMIs", ""), ifelse(fail_genes, "few genes", ""),
                                     ifelse(fail_high, "many genes", ""), ifelse(fail_mito, "high mito", ""))))
data.table::fwrite(data.frame(cell = colnames(obj), sample = md$sample, n_counts = md$nCount_RNA, n_genes = md$nFeature_RNA,
                              percent_mt = round(md$percent_mt, 3), kept = keep, removed_for = gsub("  +", "; ", why)),
                   file.path(out_dir, "cells_qc.csv.gz"))

per <- do.call(rbind, lapply(split(seq_len(nrow(md)), md$sample), function(i) {
  d <- md[i, ]
  data.frame(sample_id = d$sample[1], cells_before = length(i), cells_after = sum(keep[i]),
             removed_fraction = round(1 - mean(keep[i]), 4),
             removed_low_counts = sum(fail_counts[i]), removed_low_genes = sum(fail_genes[i]),
             removed_high_genes = sum(fail_high[i]), removed_high_mito = sum(fail_mito[i]),
             median_counts = median(d$nCount_RNA), median_genes = median(d$nFeature_RNA), median_mito_pct = round(median(d$percent_mt), 2))
}))
write_table(th, file.path(out_dir, "qc_thresholds.csv"))
write_table(per, file.path(out_dir, "qc_per_sample.csv"))

flags <- list()
flag <- function(s, f, msg) flags[[length(flags) + 1]] <<- list(sample_id = s, flag = f, message = msg)
for (i in seq_len(nrow(per))) {
  r <- per[i, ]
  if (r$cells_after < params$min_cells_per_sample) flag(r$sample_id, "few_cells", sprintf("%s keeps %d cells after QC (fewer than %d).", r$sample_id, r$cells_after, params$min_cells_per_sample))
  if (r$removed_fraction > params$max_removed_fraction) flag(r$sample_id, "high_removal", sprintf("%s lost %.0f%% of its cells in QC.", r$sample_id, 100 * r$removed_fraction))
  if (r$median_mito_pct > 10) flag(r$sample_id, "high_mito", sprintf("%s: median %.1f%% mitochondrial UMIs (stressed or dying cells).", r$sample_id, r$median_mito_pct))
}
write_json_file(list(method = params$qc_method, nmads = nm, mito_pattern = mito,
                     cells_before = nrow(md), cells_after = sum(keep), removed_fraction = round(1 - mean(keep), 4),
                     rule = if (params$qc_method == "mad") sprintf("per sample: median +/- %g MADs (log10 UMIs and genes; %% mitochondrial), never looser than %d UMIs, %d genes, %g%% mitochondrial",
                                                                   nm, params$min_counts, params$min_genes, params$max_mito_pct)
                            else sprintf(">= %d UMIs, >= %d genes, <= %g%% mitochondrial", params$min_counts, params$min_genes, params$max_mito_pct),
                     flags = flags), file.path(out_dir, "qc_summary.json"))

# ---- Figures ---------------------------------------------------------------------------------------
long <- rbind(data.frame(sample = md$sample, metric = "UMIs per cell", value = md$nCount_RNA, keep = keep),
              data.frame(sample = md$sample, metric = "genes per cell", value = md$nFeature_RNA, keep = keep),
              data.frame(sample = md$sample, metric = "% mitochondrial", value = md$percent_mt, keep = keep))
lines <- rbind(data.frame(sample = th$sample_id, metric = "UMIs per cell", value = th$min_counts),
               data.frame(sample = th$sample_id, metric = "genes per cell", value = th$min_genes),
               data.frame(sample = th$sample_id, metric = "genes per cell", value = th$max_genes),
               data.frame(sample = th$sample_id, metric = "% mitochondrial", value = th$max_mito_pct))
lines <- lines[is.finite(lines$value), ]
p <- ggplot(long, aes(sample, value)) + geom_violin(fill = "#56B4E9", colour = NA, scale = "width") +
  geom_point(data = lines, aes(sample, value), shape = 95, size = 9, colour = "#D55E00") +
  facet_wrap(~metric, scales = "free_y", ncol = 1) + theme_codebank(11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + labs(x = NULL, y = NULL, title = "Cell QC per sample (orange: limits)")
save_plot(p, file.path(out_dir, "qc_violins.png"), width = max(6, 0.5 * nrow(th) + 3), height = 8)
ss <- md[sample.int(nrow(md), min(nrow(md), 20000)), ]
p <- ggplot(ss, aes(nCount_RNA, nFeature_RNA, colour = percent_mt)) + geom_point(size = 0.3) + scale_x_log10() + scale_y_log10() +
  scale_colour_viridis_c(name = "% mito") + theme_codebank(11) + labs(x = "UMIs per cell", y = "genes per cell", title = "UMIs vs genes")
save_plot(p, file.path(out_dir, "qc_scatter.png"), width = 6.5, height = 5)

obj <- subset(obj, cells = colnames(obj)[keep])
save_sc(obj, run_dir, STEP)
write_step_provenance(run_dir, STEP, started, params_used = params[c("qc_method", "qc_nmads", "min_genes", "min_counts", "max_genes", "max_mito_pct",
                                                                     "min_cells_per_sample", "max_removed_fraction")],
                      packages = c("Seurat"), outputs = list.files(out_dir))
log_info(sprintf("Step SC02 done: %d of %d cells kept (%.1f%% removed); %d sample flag(s).", sum(keep), length(keep), 100 * (1 - mean(keep)), length(flags)))
