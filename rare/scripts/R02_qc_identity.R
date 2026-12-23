#!/usr/bin/env Rscript
# =============================================================================
# R02_qc_identity.R  --  is every sample usable, and is it the person it is said to be?
# =============================================================================
# * library size and detected genes per sample (very low ones are flagged, not removed)
# * sex from the RNA (XIST against Y-chromosome genes) compared with the sheet
# * PCA of the cohort (variance-stabilised counts), probands marked; samples far from the rest flagged
# * DNA-RNA identity: for samples with both a VCF and allele counts, the share of heterozygous DNA SNVs
#   where the RNA shows both alleles (low = possibly a different person's RNA)
# Outputs: qc_samples.csv, qc_summary.json, figures/library_sizes.png, figures/pca.png, figures/sex_check.png
# =============================================================================

REPO_ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "rare/scripts/x"), "..", ".."))
})
source(file.path(REPO_ROOT, "R", "utils.R"))
source(file.path(REPO_ROOT, "rare", "R", "rare_utils.R"))
suppressPackageStartupMessages(library(ggplot2))

STEP <- "R02_qc_identity"
S <- rare_step_start(STEP, "Rare-disease step R02: QC and sample identity.")
params <- S$params; run_dir <- S$run_dir; out <- S$out
fig <- step_dir(out, "figures")
samples <- read_rare_samples(run_dir)
counts <- read_rare_counts(run_dir)
gp <- file.path(run_dir, "R01_validate_inputs", "genes.csv.gz")
genes <- if (file.exists(gp)) read_table_file(gp) else NULL
qc <- data.frame(sample_id = samples$sample_id, role = samples$role, sex_reported = samples$sex)
notes <- list()

if (!is.null(counts)) {
  lib <- colSums(counts); det <- colSums(counts >= 5)
  qc$library_size <- unname(lib[qc$sample_id]); qc$genes_detected <- unname(det[qc$sample_id])
  med <- median(lib, na.rm = TRUE)
  qc$low_library <- !is.na(qc$library_size) & qc$library_size < med / 4
  # ---- sex from the RNA ---------------------------------------------------------------
  lab <- toupper(gene_label(rownames(counts), genes))
  cpm <- t(t(counts) / pmax(lib, 1) * 1e6)
  ygenes <- intersect(c("RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY"), lab)
  if ("XIST" %in% lab && length(ygenes)) {
    xist <- log2(1 + cpm[match("XIST", lab), ]); y <- log2(1 + colMeans(cpm[lab %in% ygenes, , drop = FALSE]))
    score <- y - xist
    qc$xist_log2cpm <- unname(xist[qc$sample_id]); qc$y_log2cpm <- unname(y[qc$sample_id])
    qc$sex_rna <- ifelse(is.na(score[qc$sample_id]), NA, ifelse(score[qc$sample_id] > 0, "male", "female"))
    qc$sex_mismatch <- !is.na(qc$sex_reported) & !is.na(qc$sex_rna) & qc$sex_reported != qc$sex_rna
    p <- ggplot(qc[!is.na(qc$xist_log2cpm), ], aes(xist_log2cpm, y_log2cpm, colour = sex_reported, shape = role %in% c("proband", "affected"))) +
      geom_point(size = 2.2, alpha = 0.85) + scale_shape_manual(values = c(16, 17), labels = c("cohort", "proband"), name = NULL) +
      labs(x = "XIST, log2(1 + CPM)", y = paste0("Y genes (", paste(ygenes, collapse = ", "), "), log2(1 + CPM)"), colour = "Sex (sheet)") + theme_codebank(11)
    save_plot(p, file.path(fig, "sex_check.png"), 6, 4.5)
    notes$sex_genes <- ygenes
  } else notes$sex_check <- "XIST or Y-chromosome genes not found among the counted genes: sex not checked from the RNA"
  # ---- PCA -------------------------------------------------------------------------------
  keep <- rowSums(counts >= 10) >= max(3, 0.05 * ncol(counts))
  v <- if (requireNamespace("DESeq2", quietly = TRUE) && sum(keep) >= 1000) {
    suppressMessages(DESeq2::vst(counts[keep, ], blind = TRUE))
  } else if (requireNamespace("DESeq2", quietly = TRUE) && sum(keep) > 50) {
    suppressMessages(DESeq2::varianceStabilizingTransformation(counts[keep, ], blind = TRUE))
  } else log2(1 + cpm[keep, ])
  top <- head(order(-apply(v, 1, var)), 500)
  pc <- prcomp(t(v[top, ]), scale. = FALSE)
  ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
  sc <- as.data.frame(pc$x[, 1:2]); sc$sample_id <- rownames(sc)
  d <- sqrt(rowSums(scale(pc$x[, 1:min(5, ncol(pc$x))])^2))
  qc$pca_distance <- unname(d[qc$sample_id])
  qc$pca_outlier <- !is.na(qc$pca_distance) & qc$pca_distance > median(d) + 4 * mad(d)
  sc <- merge(sc, qc[, c("sample_id", "role")], by = "sample_id")
  sc$is_proband <- sc$role %in% c("proband", "affected")
  p <- ggplot(sc, aes(PC1, PC2)) + geom_point(data = sc[!sc$is_proband, ], colour = "grey60", size = 1.8, alpha = 0.8) +
    geom_point(data = sc[sc$is_proband, ], colour = "#D55E00", size = 3) +
    geom_text(data = sc[sc$is_proband, ], aes(label = sample_id), colour = "#D55E00", vjust = -0.9, size = 3.2) +
    labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2]),
         title = "Cohort PCA (500 most variable genes)", subtitle = "Orange: probands. A proband far from the cohort may differ in tissue or protocol.") +
    theme_codebank(11)
  save_plot(p, file.path(fig, "pca.png"), 6.5, 5)
  p <- ggplot(qc[!is.na(qc$library_size), ], aes(reorder(sample_id, library_size), library_size / 1e6, fill = role %in% c("proband", "affected"))) +
    geom_col() + scale_fill_manual(values = c("grey70", "#D55E00"), labels = c("cohort", "proband"), name = NULL) +
    geom_hline(yintercept = med / 4e6, linetype = 2) + labs(x = NULL, y = "Reads (millions)", title = "Library size per sample",
                                                         subtitle = "Dashed: a quarter of the median (below = flagged)") +
    theme_codebank(10) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  save_plot(p, file.path(fig, "library_sizes.png"), 7, 3.8)
}

# ---- DNA-RNA identity ------------------------------------------------------------------------
qc$dna_rna_concordance <- NA_real_; qc$dna_rna_sites <- NA_integer_
both <- which(!is.na(samples$vcf) & !is.na(samples$allele_counts))
for (i in both) {
  v <- read_vcf_simple(samples$vcf[i], samples$sample_id[i])
  v <- v[is_het(v$gt) & nchar(v$ref) == 1 & nchar(v$alt) == 1, ]
  a <- read_allele_counts(samples$allele_counts[i])
  a <- a[a$total_count >= as.integer(params$mae_min_coverage), ]
  k <- merge(v[, c("chr", "pos")], a, by = c("chr", "pos"))
  if (nrow(k) >= 20) {
    fr <- k$alt_count / k$total_count
    qc$dna_rna_concordance[qc$sample_id == samples$sample_id[i]] <- mean(fr > 0.05 & fr < 0.95)
    qc$dna_rna_sites[qc$sample_id == samples$sample_id[i]] <- nrow(k)
  }
}
qc$identity_flag <- !is.na(qc$dna_rna_concordance) & qc$dna_rna_concordance < 0.5

write_table(qc, file.path(out, "qc_samples.csv"))
flag <- function(col) if (col %in% names(qc)) qc$sample_id[which(qc[[col]])] else character(0)
summ <- list(low_library = as.list(flag("low_library")), sex_mismatch = as.list(flag("sex_mismatch")),
             pca_outliers = as.list(flag("pca_outlier")), identity_flags = as.list(flag("identity_flag")), notes = notes)
write_json_file(summ, file.path(out, "qc_summary.json"))
for (k in c("low_library", "sex_mismatch", "pca_outliers", "identity_flags")) if (length(summ[[k]])) log_warn(k, ": ", paste(unlist(summ[[k]]), collapse = ", "))
write_step_provenance(run_dir, STEP, S$started, params[c("mae_min_coverage")], packages = c("DESeq2", "ggplot2"),
                      outputs = list.files(out, full.names = TRUE, recursive = TRUE), notes = notes)
log_info("R02 finished")
