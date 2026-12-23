#!/usr/bin/env Rscript
# =============================================================================
# R03_expression_outliers.R  --  genes far too low or far too high in one person (OUTRIDER)
# =============================================================================
# OUTRIDER (Brechtmann et al. 2018) learns what each gene's expression should be in each sample from the
# whole cohort (a denoising autoencoder removes batch, sex and other hidden effects), then tests every
# gene in every sample against a negative binomial: a sample-wise FDR below outrider_padj = an outlier.
# Genes are tested if expressed (FPKM > fpkm_cutoff in at least 5% of samples; without a GTF, enough reads).
# Outputs: outrider_results.csv.gz (every gene x sample), outliers.csv (outliers of all samples),
#          outliers_per_sample.csv, <proband>/expression.csv, figures/<proband>_volcano.png,
#          figures/<proband>_<gene>_rank.png, figures/outliers_per_sample.png, ods.rds, expression_summary.json
# =============================================================================

REPO_ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "rare/scripts/x"), "..", ".."))
})
source(file.path(REPO_ROOT, "R", "utils.R"))
source(file.path(REPO_ROOT, "rare", "R", "rare_utils.R"))
suppressPackageStartupMessages({ library(ggplot2); library(OUTRIDER) })

STEP <- "R03_expression_outliers"
S <- rare_step_start(STEP, "Rare-disease step R03: expression outliers (OUTRIDER).")
params <- S$params; run_dir <- S$run_dir; out <- S$out
if (!isTRUE(params$do_expression)) {
  write_json_file(list(ran = FALSE, reason = "no counts for a large enough cohort (see the input check)"), file.path(out, "expression_summary.json"))
  log_info("R03 skipped: no expression analysis for this run"); quit(save = "no", status = 0)
}
fig <- step_dir(out, "figures")
set.seed(as.integer(params$seed))
samples <- read_rare_samples(run_dir)
counts <- read_rare_counts(run_dir)
gp <- file.path(run_dir, "R01_validate_inputs", "genes.csv.gz")
genes <- if (file.exists(gp)) read_table_file(gp) else NULL
pro <- intersect(unlist(params$probands), colnames(counts))
cand <- toupper(unlist(params$candidate_genes))

ods <- OutriderDataSet(countData = counts)
k <- match_genes(rownames(counts), genes)
if (!is.null(genes) && mean(!is.na(k)) > 0.5) {
  len <- genes$length[k]
  ods <- ods[!is.na(len), ]
  SummarizedExperiment::rowData(ods)$basepairs <- len[!is.na(len)]
  ods <- filterExpression(ods, fpkmCutoff = as.numeric(params$fpkm_cutoff), percentile = 0.95, filterGenes = TRUE, minCounts = TRUE)
  filt <- sprintf("FPKM > %s in at least 5%% of samples", params$fpkm_cutoff)
} else {
  keep <- rowSums(counts(ods) >= as.integer(params$min_counts_no_gtf)) >= max(1, ceiling(0.05 * ncol(ods)))
  ods <- ods[keep, ]
  filt <- sprintf("at least %s reads in 5%% of samples (no GTF for FPKM)", params$min_counts_no_gtf)
}
log_info(sprintf("%d of %d genes are expressed enough to test (%s)", nrow(ods), nrow(counts), filt))
ods <- estimateSizeFactors(ods)
q <- params$encoding_dim
if (identical(q, "auto") || is.null(q)) {
  bq <- estimateBestQ(ods, BPPARAM = BiocParallel::SerialParam())   # optimal hard threshold (OUTRIDER >= 1.20)
  q <- if (methods::is(bq, "OutriderDataSet")) getBestQ(bq) else bq
  log_info("encoding dimension (hidden confounders) chosen by OUTRIDER: q = ", q)
}
q <- as.integer(q)
ods <- OUTRIDER(ods, q = q, iterations = as.integer(params$outrider_iterations), BPPARAM = BiocParallel::SerialParam())
saveRDS(ods, file.path(out, "ods.rds"))

res <- as.data.frame(results(ods, all = TRUE))
res$gene_name <- gene_label(res$geneID, genes)
res$aberrant <- res$padjust < as.numeric(params$outrider_padj) & abs(res$zScore) >= as.numeric(params$outrider_min_abs_z)
res$direction <- ifelse(res$zScore < 0, "low", "high")
res <- res[order(res$sampleID, res$pValue), ]
res$rank_in_sample <- ave(res$pValue, res$sampleID, FUN = function(p) rank(p, ties.method = "first"))
res$candidate_gene <- toupper(res$gene_name) %in% cand | toupper(res$geneID) %in% cand
cols <- c("sampleID", "geneID", "gene_name", "pValue", "padjust", "zScore", "l2fc", "rawcounts", "normcounts", "meanCorrected",
          "aberrant", "direction", "rank_in_sample", "candidate_gene")
data.table::fwrite(res[, cols], file.path(out, "outrider_results.csv.gz"))
ab <- res[res$aberrant, cols]
write_table(ab, file.path(out, "outliers.csv"))
per <- as.data.frame(table(factor(ab$sampleID, levels = colnames(ods))), stringsAsFactors = FALSE)
names(per) <- c("sample_id", "n_outliers")
per$role <- samples$role[match(per$sample_id, samples$sample_id)]
lim <- max(3 * median(per$n_outliers), 20)
per$too_many <- per$n_outliers > lim
write_table(per, file.path(out, "outliers_per_sample.csv"))
p <- ggplot(per, aes(reorder(sample_id, n_outliers), n_outliers, fill = role %in% c("proband", "affected"))) + geom_col() +
  scale_fill_manual(values = c("grey70", "#D55E00"), labels = c("cohort", "proband"), name = NULL) +
  labs(x = NULL, y = "Expression outliers", title = "Expression outliers per sample",
       subtitle = "Most samples have few; a sample with very many may differ in quality or protocol") +
  theme_codebank(10) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
save_plot(p, file.path(fig, "outliers_per_sample.png"), 7, 3.8)

nc <- counts(ods, normalized = TRUE)
for (s in pro) {
  r <- res[res$sampleID == s, ]
  dir.create(file.path(out, s), showWarnings = FALSE)
  write_table(r[, cols], file.path(out, s, "expression.csv"))
  r$lab <- ifelse(r$aberrant | (r$candidate_gene & r$pValue < 0.05), r$gene_name, NA)
  p <- ggplot(r, aes(zScore, -log10(pValue))) +
    geom_point(aes(colour = aberrant), size = 1.3, alpha = 0.75) +
    scale_colour_manual(values = c(`FALSE` = "grey65", `TRUE` = "#D55E00"), labels = c("not an outlier", "outlier"), name = NULL) +
    geom_text(aes(label = lab), size = 3, vjust = -0.7, na.rm = TRUE, check_overlap = TRUE) +
    labs(x = "z score (negative = lower than expected)", y = expression(-log[10]~italic(P)),
         title = paste("Expression outliers:", s), subtitle = sprintf("%d genes tested; outlier = sample-wise FDR < %s", nrow(r), params$outrider_padj)) +
    theme_codebank(11)
  save_plot(p, file.path(fig, paste0(s, "_volcano.png")), 6.5, 5)
  top <- head(r$geneID[r$aberrant], 6)
  for (g in top) {
    d <- data.frame(sample_id = colnames(nc), value = nc[g, ])
    d <- d[order(d$value), ]; d$rank <- seq_len(nrow(d)); d$is_s <- d$sample_id == s
    nm <- r$gene_name[match(g, r$geneID)]
    p <- ggplot(d, aes(rank, value + 1)) + geom_point(aes(colour = is_s, size = is_s)) + scale_y_log10() +
      scale_colour_manual(values = c("grey60", "#D55E00"), guide = "none") + scale_size_manual(values = c(1.4, 3.4), guide = "none") +
      labs(x = "Sample rank", y = "Normalised counts + 1", title = paste0(nm, " in ", s),
           subtitle = sprintf("z = %.1f, FDR = %.2g; orange = %s, grey = cohort", r$zScore[match(g, r$geneID)], r$padjust[match(g, r$geneID)], s)) +
      theme_codebank(11)
    save_plot(p, file.path(fig, sprintf("%s_%s_rank.png", s, make.names(nm))), 5.5, 4)
  }
}
summ <- list(ran = TRUE, genes_tested = nrow(ods), filter = filt, encoding_dim = q, cohort = ncol(ods),
             padj_cutoff = params$outrider_padj, median_outliers_per_sample = median(per$n_outliers),
             samples_with_too_many = as.list(per$sample_id[per$too_many]),
             probands = lapply(setNames(pro, pro), function(s) {
               r <- ab[ab$sampleID == s, ]
               list(n_outliers = nrow(r), low = sum(r$direction == "low"), high = sum(r$direction == "high"),
                    top = head(lapply(seq_len(nrow(r)), function(i) list(gene = r$gene_name[i], z = round(r$zScore[i], 2),
                                                                         padj = signif(r$padjust[i], 3))), 10))
             }))
write_json_file(summ, file.path(out, "expression_summary.json"))
write_step_provenance(run_dir, STEP, S$started, params[c("fpkm_cutoff", "min_counts_no_gtf", "encoding_dim", "outrider_padj", "outrider_min_abs_z", "outrider_iterations")],
                      packages = c("OUTRIDER", "DESeq2", "ggplot2"), outputs = list.files(out, full.names = TRUE, recursive = TRUE),
                      notes = list(encoding_dim = q, genes_tested = nrow(ods)))
log_info(sprintf("R03 finished: %d outliers in total; probands: %s", nrow(ab),
                 paste(vapply(pro, function(s) sprintf("%s %d", s, sum(ab$sampleID == s)), ""), collapse = ", ")))
