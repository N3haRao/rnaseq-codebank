#!/usr/bin/env Rscript
# =============================================================================
# SC08_composition.R  --  do cell-type proportions differ between the groups?
# =============================================================================
# Cells per sample and cell type, as proportions of each sample's cells. The test
# uses samples as replicates (never cells): propeller (speckle package), a
# moderated t-test on logit-transformed proportions; with covariates (e.g. donor
# for paired samples) they are in its design. FDR (Benjamini-Hochberg) over cell types.
# Needs >= 2 samples per group; otherwise only the proportions are reported.
#
# Outputs (in <run_dir>/SC08_composition/): cells_per_sample_and_type.csv,
# proportions.csv, composition_test.csv, composition_summary.json, composition.png
# =============================================================================

REPO_ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "scrna/scripts/x"), "..", ".."))
})
source(file.path(REPO_ROOT, "R", "utils.R"))
source(file.path(REPO_ROOT, "scrna", "R", "scrna_utils.R"))
suppressPackageStartupMessages({ library(Seurat); library(ggplot2) })

STEP <- "SC08_composition"
started <- Sys.time()
params <- load_scrna_params(step_args()$run_dir)
run_dir <- params$run_dir
out_dir <- step_dir(run_dir, STEP)
obj <- load_sc(run_dir, STEP)
cond <- params$condition; ref <- params$reference_level; test <- params$test_level; covs <- params$covariates
md <- obj[[]]
md <- md[md[[cond]] %in% c(ref, test), , drop = FALSE]
log_info(sprintf("Step SC08: cell-type composition, %s vs %s (%d samples)", test, ref, length(unique(md$sample))))

counts <- as.data.frame.matrix(table(md$sample, md$cell_type))
props <- counts / rowSums(counts)
samp <- unique(md[, c("sample", cond, covs), drop = FALSE]); rownames(samp) <- samp$sample
write_table(cbind(sample_id = rownames(counts), group = samp[rownames(counts), cond], counts), file.path(out_dir, "cells_per_sample_and_type.csv"))
write_table(cbind(sample_id = rownames(props), group = samp[rownames(props), cond], round(props, 5)), file.path(out_dir, "proportions.csv"))

n_ref <- sum(samp[[cond]] == ref); n_test <- sum(samp[[cond]] == test)
tested <- FALSE; res <- NULL; reason <- NULL
if (min(n_ref, n_test) < 2) {
  reason <- sprintf("Not tested: %s has %d and %s %d samples; the test needs at least 2 per group.", ref, n_ref, test, n_test)
  log_warn(reason)
} else if (ncol(counts) < 2) {
  reason <- "Not tested: only one cell type."
  log_warn(reason)
} else {
  suppressPackageStartupMessages(library(speckle))
  grp <- factor(md[[cond]], levels = c(ref, test))
  if (!length(covs)) {
    r <- speckle::propeller(clusters = md$cell_type, sample = md$sample, group = grp, transform = "logit")
  } else {
    tp <- speckle::getTransformedProps(clusters = md$cell_type, sample = md$sample, transform = "logit")
    sd <- samp[colnames(tp$Proportions), , drop = FALSE]
    g <- factor(sd[[cond]], levels = c(ref, test))
    des <- model.matrix(as.formula(paste("~ 0 + g +", paste(sprintf("`%s`", covs), collapse = " + "))), data = cbind(sd, g = g))
    contr <- setNames(rep(0, ncol(des)), colnames(des)); contr[paste0("g", ref)] <- -1; contr[paste0("g", test)] <- 1
    r <- speckle::propeller.ttest(tp, design = des, contrasts = contr, robust = TRUE, trend = FALSE, sort = FALSE)
  }
  ct <- rownames(r)
  pr <- colMeans(props[samp[rownames(props), cond] == ref, ct, drop = FALSE]); pt <- colMeans(props[samp[rownames(props), cond] == test, ct, drop = FALSE])
  res <- data.frame(cell_type = ct, mean_proportion_reference = round(pr, 5), mean_proportion_test = round(pt, 5),
                    ratio_test_vs_reference = round(pt / pmax(pr, 1e-9), 4), pvalue = signif(r$P.Value, 4), fdr = signif(r$FDR, 4))
  res$significant <- !is.na(res$fdr) & res$fdr < params$composition_fdr_cutoff
  res$direction <- ifelse(!res$significant, "not significant", ifelse(res$ratio_test_vs_reference > 1, "more in test", "less in test"))
  res <- res[order(res$pvalue), ]
  names(res)[2:3] <- c(paste0("mean_proportion_", ref), paste0("mean_proportion_", test))
  write_table(res, file.path(out_dir, "composition_test.csv"))
  tested <- TRUE
}
write_json_file(list(method = if (tested) sprintf("propeller (speckle %s): moderated t-test on logit proportions, samples as replicates%s; BH FDR",
                                                  as.character(packageVersion("speckle")), if (length(covs)) paste0(", design ~ ", paste(covs, collapse = " + "), " + group") else "") else "not tested",
                     comparison = sprintf("%s vs %s", test, ref), samples = setNames(list(n_ref, n_test), c(ref, test)), tested = tested, reason = reason,
                     fdr_cutoff = params$composition_fdr_cutoff,
                     n_significant = if (tested) sum(res$significant) else 0,
                     significant = if (tested) lapply(which(res$significant), function(i) list(cell_type = res$cell_type[i], direction = res$direction[i],
                                                                                            ratio = res$ratio_test_vs_reference[i], fdr = res$fdr[i])) else list()),
                file.path(out_dir, "composition_summary.json"))

long <- data.frame(sample = rep(rownames(props), ncol(props)), cell_type = rep(colnames(props), each = nrow(props)), p = unlist(props))
long$group <- samp[long$sample, cond]
long$group <- factor(long$group, levels = c(ref, test))
lev <- names(sort(colSums(counts), decreasing = TRUE))
long$cell_type <- factor(long$cell_type, levels = lev)
p <- ggplot(long, aes(sample, p, fill = cell_type)) + geom_col(width = 0.9) + facet_grid(~group, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = setNames(many_colours(length(lev)), lev)) + scale_y_continuous(labels = function(x) paste0(100 * x, "%")) +
  theme_codebank(11) + theme(axis.text.x = element_text(angle = 45, hjust = 1)) + labs(x = NULL, y = "share of the sample's cells", fill = NULL,
                                                                                      title = "Cell-type composition per sample")
save_plot(p, file.path(out_dir, "composition.png"), width = max(7, 0.45 * nrow(props) + 4), height = 5.5)
write_step_provenance(run_dir, STEP, started, params_used = params[c("condition", "reference_level", "test_level", "covariates", "composition_fdr_cutoff")],
                      packages = c("speckle"), outputs = list.files(out_dir))
log_info(sprintf("Step SC08 done: %s.", if (tested) sprintf("%d of %d cell types differ (FDR < %g)", sum(res$significant), nrow(res), params$composition_fdr_cutoff) else reason))
