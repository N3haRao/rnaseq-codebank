#!/usr/bin/env Rscript
# =============================================================================
# SC09_pseudobulk_de.R  --  differential expression per cell type (pseudobulk)
# =============================================================================
# For each cell type: the raw counts of its cells are summed per sample (one
# "pseudobulk" profile per sample), and the samples are compared with the code
# bank's DESeq2 analysis (R/deseq.R, the same function as the main pipeline's
# step 04): design ~ covariates + condition, low-count filter, Wald test, BH
# padj, apeglm-shrunken log2FC; significant = padj < padj_cutoff and
# |shrunken log2FC| > log2fc_cutoff. Samples are the replicates: testing cells
# as if they were replicates gives far too many false positives.
# A sample contributes to a cell type with >= pb_min_cells cells of it; a cell type is
# tested when >= pb_min_samples samples per group remain. Unassigned cells are not tested.
# Positive log2FoldChange = higher in test_level than in reference_level.
#
# Outputs (in <run_dir>/SC09_pseudobulk_de/): pseudobulk_de_all.csv, pseudobulk_de_significant.csv,
# per cell type <type>/de_results_all.csv, de_results_significant.csv, pseudobulk_counts.csv.gz,
# pseudobulk_summary.json, de_genes_per_cell_type.png, top_genes_heatmap.png
# =============================================================================

REPO_ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "scrna/scripts/x"), "..", ".."))
})
source(file.path(REPO_ROOT, "R", "utils.R"))
source(file.path(REPO_ROOT, "R", "deseq.R"))
source(file.path(REPO_ROOT, "scrna", "R", "scrna_utils.R"))
suppressPackageStartupMessages({ library(Seurat); library(ggplot2); library(Matrix) })

STEP <- "SC09_pseudobulk_de"
started <- Sys.time()
params <- load_scrna_params(step_args()$run_dir)
run_dir <- params$run_dir
out_dir <- step_dir(run_dir, STEP)
cond <- params$condition; ref <- params$reference_level; test <- params$test_level; covs <- params$covariates
log_info(sprintf("Step SC09: pseudobulk DE per cell type, %s vs %s (DESeq2 %s)", test, ref, as.character(packageVersion("DESeq2"))))

summary <- list(method = sprintf("pseudobulk (raw counts summed per sample and cell type), DESeq2 %s Wald test (R/deseq.R, as the main pipeline)",
                                 as.character(packageVersion("DESeq2"))),
                comparison = sprintf("%s vs %s", test, ref),
                sign_convention = sprintf("positive log2FoldChange = higher in '%s' than in '%s'", test, ref),
                design_formula = params$design_formula, significance_rule = sprintf("padj < %g and |shrunken log2FC| > %g", params$padj_cutoff, params$log2fc_cutoff),
                pb_min_cells = params$pb_min_cells, pb_min_samples = params$pb_min_samples, cell_types = list(), not_tested = list())
if (!isTRUE(params$de_possible)) {
  msg <- sprintf("Not run: pseudobulk DE needs at least %d samples per group (%s).", params$pb_min_samples,
                 paste(sprintf("%s %s", names(params$group_sizes), unlist(params$group_sizes)), collapse = ", "))
  log_warn(msg)
  summary$tested <- FALSE; summary$reason <- msg
  write_json_file(summary, file.path(out_dir, "pseudobulk_summary.json"))
  write_step_provenance(run_dir, STEP, started, params_used = params[c("pb_min_cells", "pb_min_samples")], outputs = list.files(out_dir))
  quit(save = "no", status = 0)
}

obj <- load_sc(run_dir, STEP)
counts <- SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")
md <- obj[[]]
use <- md[[cond]] %in% c(ref, test) & md$cell_type != "unassigned"
gid <- data.table::fread(file.path(run_dir, "SC01_validate_scrna", "gene_ids.csv"), data.table = FALSE)
samp_all <- unique(md[use, c("sample", cond, covs), drop = FALSE]); rownames(samp_all) <- samp_all$sample

all_tabs <- list()
pb_pca <- list()
for (ct in names(sort(table(md$cell_type[use]), decreasing = TRUE))) {
  cells <- use & md$cell_type == ct
  n_per <- table(md$sample[cells])
  keep_s <- names(n_per)[n_per >= params$pb_min_cells]
  sd <- samp_all[keep_s, , drop = FALSE]
  n_r <- sum(sd[[cond]] == ref); n_t <- sum(sd[[cond]] == test)
  if (min(n_r, n_t) < params$pb_min_samples) {
    why <- sprintf("%d %s and %d %s samples with >= %d cells (needs %d per group)", n_r, ref, n_t, test, params$pb_min_cells, params$pb_min_samples)
    summary$not_tested[[ct]] <- why; log_warn(sprintf("%s: not tested (%s).", ct, why)); next
  }
  pb <- sum_by_group(counts[, cells & md$sample %in% keep_s, drop = FALSE], md$sample[cells & md$sample %in% keep_s])
  pb <- as.matrix(pb[, keep_s, drop = FALSE]); storage.mode(pb) <- "integer"
  meta <- data.frame(sample_id = keep_s, sd[keep_s, c(cond, covs), drop = FALSE], check.names = FALSE, stringsAsFactors = FALSE)
  names(meta) <- c("sample_id", cond, covs)
  use_covs <- covs
  if (length(covs)) {
    mm <- model.matrix(as.formula(paste("~", paste(c(sprintf("`%s`", covs), sprintf("`%s`", cond)), collapse = " + "))), meta)
    if (qr(mm)$rank < ncol(mm) || nrow(mm) <= ncol(mm)) {
      log_warn(sprintf("%s: the design with %s cannot be fitted on these samples; tested without the covariates.", ct, paste(covs, collapse = ", ")))
      use_covs <- character(0)
    }
  }
  p <- list(condition = cond, reference_level = ref, test_level = test, covariates = use_covs, numeric_covariates = character(0),
            min_count = params$min_count, min_samples = if (is.null(params$min_samples)) min(n_r, n_t) else min(params$min_samples, min(n_r, n_t)),
            padj_cutoff = params$padj_cutoff, log2fc_cutoff = params$log2fc_cutoff, lfc_shrinkage = params$lfc_shrinkage)
  log_info(sprintf("%s: %d cells, %d %s + %d %s samples", ct, sum(cells & md$sample %in% keep_s), n_r, ref, n_t, test))
  fit <- tryCatch(deseq2_two_group(pb, meta, p), error = function(e) e)
  if (inherits(fit, "error")) { summary$not_tested[[ct]] <- paste("DESeq2 failed:", conditionMessage(fit)); log_warn(ct, ": DESeq2 failed: ", conditionMessage(fit)); next }
  tab <- fit$table
  tab <- cbind(cell_type = ct, gene = tab$gene_id, gene_id = gid$gene_id[match(tab$gene_id, gid$gene)], tab[, setdiff(names(tab), "gene_id")])
  tab <- tab[order(is.na(tab$padj), tab$padj, tab$pvalue), ]
  for (cc in c("baseMean", "log2FoldChange", "lfcSE", "log2FoldChange_unshrunken", "stat", paste0("mean_normalized_", c(ref, test)))) tab[[cc]] <- signif(tab[[cc]], 6)
  d <- file.path(out_dir, safe_file_name(ct)); dir.create(d, showWarnings = FALSE)
  write_table(tab, file.path(d, "de_results_all.csv"))
  write_table(tab[tab$significant, ], file.path(d, "de_results_significant.csv"))
  data.table::fwrite(data.frame(gene = rownames(pb), pb, check.names = FALSE), file.path(d, "pseudobulk_counts.csv.gz"))
  # samples on a PCA of this cell type's pseudobulk profiles (VST, top 500 variable genes) (v0.9.0)
  pc <- tryCatch({
    v <- SummarizedExperiment::assay(DESeq2::varianceStabilizingTransformation(fit$dds, blind = TRUE))
    v <- v[order(-apply(v, 1, var))[seq_len(min(500, nrow(v)))], , drop = FALSE]
    pr <- prcomp(t(v)); ve <- round(100 * pr$sdev^2 / sum(pr$sdev^2), 1)
    data.frame(cell_type = ct, sample_id = colnames(v), group = meta[[cond]][match(colnames(v), meta$sample_id)],
               PC1 = round(pr$x[, 1], 4), PC2 = if (ncol(pr$x) > 1) round(pr$x[, 2], 4) else 0,
               pct_PC1 = ve[1], pct_PC2 = if (length(ve) > 1) ve[2] else 0)
  }, error = function(e) { log_warn(ct, ": pseudobulk PCA not drawn: ", conditionMessage(e)); NULL })
  if (!is.null(pc)) pb_pca[[ct]] <- pc
  up <- tab[tab$direction == "up", ]; dn <- tab[tab$direction == "down", ]
  summary$cell_types[[ct]] <- list(folder = safe_file_name(ct), n_cells = sum(cells & md$sample %in% keep_s),
                                   samples = setNames(list(n_r, n_t), c(ref, test)), covariates_used = use_covs,
                                   n_genes_tested = nrow(tab), n_significant = sum(tab$significant), n_up = nrow(up), n_down = nrow(dn),
                                   lfc_shrinkage_used = fit$shrink_used,
                                   top_up = head(up$gene, 10), top_down = head(dn$gene, 10))
  all_tabs[[ct]] <- tab
}
summary$tested <- length(all_tabs) > 0
if (!summary$tested) summary$reason <- "No cell type had enough samples with enough cells."
allt <- if (length(all_tabs)) do.call(rbind, all_tabs) else data.frame()
if (nrow(allt)) {
  write_table(allt, file.path(out_dir, "pseudobulk_de_all.csv"))
  if (length(pb_pca)) write_table(do.call(rbind, pb_pca), file.path(out_dir, "pseudobulk_pca.csv"))
  write_table(allt[allt$significant, ], file.path(out_dir, "pseudobulk_de_significant.csv"))
  cnt <- do.call(rbind, lapply(names(summary$cell_types), function(ct) data.frame(cell_type = ct, direction = c("up", "down"),
                                                                                   n = c(summary$cell_types[[ct]]$n_up, -summary$cell_types[[ct]]$n_down))))
  cnt$cell_type <- factor(cnt$cell_type, levels = rev(names(summary$cell_types)))
  p <- ggplot(cnt, aes(cell_type, n, fill = direction)) + geom_col() + coord_flip() + geom_hline(yintercept = 0) +
    scale_fill_manual(values = c(up = params$up_colour, down = params$down_colour)) + theme_codebank(11) +
    labs(x = NULL, y = sprintf("genes (down < 0 < up in %s)", test), fill = NULL, title = sprintf("Significant genes per cell type, %s vs %s", test, ref))
  save_plot(p, file.path(out_dir, "de_genes_per_cell_type.png"), width = 7, height = max(3.5, 0.35 * length(all_tabs) + 2))
  top <- unique(unlist(lapply(all_tabs, function(t) head(t$gene[t$significant], 5))))
  if (length(top) >= 2 && length(all_tabs) >= 2) {
    m <- sapply(all_tabs, function(t) t$log2FoldChange[match(top, t$gene)]); rownames(m) <- top
    m[is.na(m)] <- 0
    lim <- max(abs(m)); brks <- seq(-lim, lim, length.out = 101)
    png(file.path(out_dir, "top_genes_heatmap.png"), width = max(5, 0.5 * ncol(m) + 3), height = max(4, 0.16 * nrow(m) + 2), units = "in", res = 200)
    pheatmap::pheatmap(m, color = colorRampPalette(c(params$down_colour, "white", params$up_colour))(100), breaks = brks, cluster_cols = ncol(m) > 2,
                       fontsize_row = 7, main = sprintf("log2FC %s vs %s: top 5 genes per cell type", test, ref))
    invisible(dev.off())
  }
}
write_json_file(summary, file.path(out_dir, "pseudobulk_summary.json"))
write_step_provenance(run_dir, STEP, started, params_used = params[c("pb_min_cells", "pb_min_samples", "min_count", "min_samples", "lfc_shrinkage",
                                                                     "padj_cutoff", "log2fc_cutoff", "covariates")],
                      packages = c("DESeq2", "apeglm", "Seurat"), outputs = list.files(out_dir))
log_info(sprintf("Step SC09 done: %d cell types tested, %d not.", length(all_tabs), length(summary$not_tested)))
