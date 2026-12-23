#!/usr/bin/env Rscript
# =============================================================================
# R05_monoallelic.R  --  genes where the RNA comes from only one of the two copies
# =============================================================================
# At a heterozygous SNV both alleles should be expressed about equally. If one allele carries at least
# mae_allele_ratio of the reads and a beta-binomial test (allowing for the over-dispersion seen across all
# sites of the cohort) says this is unlikely by chance, the gene shows mono-allelic expression (MAE): the
# other copy may be silenced, deleted, or its RNA degraded (e.g. a nonsense variant -> NMD). "MAE for the
# alternative allele" (the reference allele is lost) is the pattern that points to a variant on the other copy.
# Genes that are mono-allelic in many cohort samples (imprinting, random X-inactivation) are marked.
# Input: per sample, allele counts at heterozygous SNVs (GATK ASEReadCounter), optionally its VCF (only its
# heterozygous SNVs are used, and their population frequency is reported).
# Outputs: <proband>/mae.csv (every tested site), mae_results.csv (MAE sites of all probands),
#          figures/<proband>_mae.png, mae_summary.json
# =============================================================================

REPO_ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "rare/scripts/x"), "..", ".."))
})
source(file.path(REPO_ROOT, "R", "utils.R"))
source(file.path(REPO_ROOT, "rare", "R", "rare_utils.R"))
suppressPackageStartupMessages(library(ggplot2))

STEP <- "R05_monoallelic"
S <- rare_step_start(STEP, "Rare-disease step R05: mono-allelic expression.")
params <- S$params; run_dir <- S$run_dir; out <- S$out
if (!isTRUE(params$do_mae)) {
  write_json_file(list(ran = FALSE, reason = "no allele counts for a proband"), file.path(out, "mae_summary.json"))
  log_info("R05 skipped: no allele counts"); quit(save = "no", status = 0)
}
fig <- step_dir(out, "figures")
samples <- read_rare_samples(run_dir)
gp <- file.path(run_dir, "R01_validate_inputs", "genes.csv.gz")
genes <- if (file.exists(gp)) read_table_file(gp) else NULL
minc <- as.integer(params$mae_min_coverage); ratio <- as.numeric(params$mae_allele_ratio); pc <- as.numeric(params$mae_padj)
cand <- toupper(unlist(params$candidate_genes))

sites_of <- function(i) {
  a <- read_allele_counts(samples$allele_counts[i])
  a <- a[a$total_count >= minc, ]
  if (!is.na(samples$vcf[i])) {
    v <- read_vcf_simple(samples$vcf[i], samples$sample_id[i])
    v <- v[is_het(v$gt) & nchar(v$ref) == 1 & nchar(v$alt) == 1, ]
    v$population_af <- population_af(v$info, unlist(params$af_info_keys))
    a <- merge(a, v[, c("chr", "pos", "population_af")], by = c("chr", "pos"))
  } else a$population_af <- NA_real_
  a$sample_id <- samples$sample_id[i]
  a
}
have <- which(!is.na(samples$allele_counts))
all_sites <- do.call(rbind, lapply(have, sites_of))
# over-dispersion of allele counts across all sites of the cohort (method of moments, around 0.5)
fr <- all_sites$alt_count / all_sites$total_count
n <- all_sites$total_count
rho <- max(0, min(0.5, (mean((fr - 0.5)^2 * n) / 0.25 - 1) / (mean(n) - 1)))
log_info(sprintf("%d sites with >= %d reads in %d samples; over-dispersion rho = %.4f", nrow(all_sites), minc, length(have), rho))

# two-sided beta-binomial test of the alternative-allele count against an expected fraction of 0.5
bb_p <- function(x, n, rho) {
  if (rho <= 1e-8) return(pmin(1, 2 * pmin(pbinom(x, n, 0.5), pbinom(x - 1, n, 0.5, lower.tail = FALSE))))
  ab <- 0.5 * (1 - rho) / rho
  vapply(seq_along(x), function(i) {
    k <- 0:n[i]
    d <- exp(lchoose(n[i], k) + lbeta(k + ab, n[i] - k + ab) - lbeta(ab, ab))
    min(1, 2 * min(sum(d[k <= x[i]]), sum(d[k >= x[i]])))
  }, 1)
}
all_sites$pValue <- bb_p(all_sites$alt_count, all_sites$total_count, rho)
all_sites$alt_fraction <- all_sites$alt_count / all_sites$total_count
all_sites$padjust <- ave(all_sites$pValue, all_sites$sample_id, FUN = function(p) p.adjust(p, "BH"))
all_sites$mae <- all_sites$padjust < pc & pmax(all_sites$alt_fraction, 1 - all_sites$alt_fraction) >= ratio
all_sites$mae_for <- ifelse(!all_sites$mae, "", ifelse(all_sites$alt_fraction >= ratio, "alternative", "reference"))
if (!is.null(genes)) {
  gr_g <- GenomicRanges::GRanges(genes$chr, IRanges::IRanges(genes$start, genes$end))
  gr_s <- GenomicRanges::GRanges(all_sites$chr, IRanges::IRanges(all_sites$pos, all_sites$pos))
  if (!any(as.character(GenomicRanges::seqnames(gr_s)) %in% genes$chr)) GenomeInfoDb::seqlevels(gr_g) <- sub("^chr", "", GenomeInfoDb::seqlevels(gr_g))
  h <- GenomicRanges::findOverlaps(gr_s, gr_g)
  lab <- tapply(genes$gene_name[S4Vectors::subjectHits(h)], S4Vectors::queryHits(h), function(z) paste(unique(z), collapse = ";"))
  all_sites$gene_name <- NA_character_
  all_sites$gene_name[as.integer(names(lab))] <- lab
} else if (!"gene_name" %in% names(all_sites)) all_sites$gene_name <- NA_character_
# how often each gene is mono-allelic in the cohort (imprinted / X-inactivated genes are common)
g_mae <- unique(all_sites[all_sites$mae & !is.na(all_sites$gene_name), c("sample_id", "gene_name")])
freq <- table(g_mae$gene_name) / length(have)
all_sites$cohort_mae_fraction <- ifelse(is.na(all_sites$gene_name), NA, as.numeric(freq[all_sites$gene_name]))
all_sites$cohort_mae_fraction[is.na(all_sites$cohort_mae_fraction) & !is.na(all_sites$gene_name)] <- 0
all_sites$candidate_gene <- toupper(ifelse(is.na(all_sites$gene_name), "", all_sites$gene_name)) %in% cand

pro <- intersect(unlist(params$probands), all_sites$sample_id)
cols <- c("sample_id", "chr", "pos", "ref", "alt", "gene_name", "ref_count", "alt_count", "total_count", "alt_fraction", "pValue", "padjust",
          "mae", "mae_for", "population_af", "cohort_mae_fraction", "candidate_gene")
cols <- intersect(cols, names(all_sites))
res <- all_sites[all_sites$sample_id %in% pro & all_sites$mae, cols]
write_table(res[order(res$sample_id, res$padjust), ], file.path(out, "mae_results.csv"))
for (s in pro) {
  r <- all_sites[all_sites$sample_id == s, ]
  dir.create(file.path(out, s), showWarnings = FALSE)
  write_table(r[order(r$pValue), cols], file.path(out, s, "mae.csv"))
  r$lab <- ifelse(r$mae, r$gene_name, NA)
  r$cls <- ifelse(r$mae, r$mae_for, "none")
  p <- ggplot(r, aes(total_count, alt_fraction)) + geom_point(aes(colour = cls), size = 1.3, alpha = 0.7) +
    scale_x_log10() + geom_hline(yintercept = c(1 - ratio, 0.5, ratio), linetype = c(2, 3, 2), colour = "grey40") +
    scale_colour_manual(values = c(none = "grey65", alternative = "#D55E00", reference = "#0072B2"),
                        breaks = c("alternative", "reference"), labels = c("MAE, alternative allele", "MAE, reference allele"), name = NULL, drop = FALSE) +
    geom_text(aes(label = lab), size = 2.9, vjust = -0.7, na.rm = TRUE, check_overlap = TRUE) +
    labs(x = "Reads over the SNV (log scale)", y = "Fraction of reads with the alternative allele",
         title = paste("Allelic expression:", s), subtitle = sprintf("%d heterozygous SNVs; MAE = one allele >= %.0f%% of reads, FDR < %s", nrow(r), 100 * ratio, pc)) +
    theme_codebank(11)
  save_plot(p, file.path(fig, paste0(s, "_mae.png")), 6.5, 5)
}
summ <- list(ran = TRUE, samples_with_allele_counts = length(have), sites_tested = nrow(all_sites), overdispersion_rho = rho,
             cutoffs = list(min_coverage = minc, allele_ratio = ratio, padj = pc),
             probands = lapply(setNames(pro, pro), function(s) {
               r <- res[res$sample_id == s, ]
               list(sites_tested = sum(all_sites$sample_id == s), n_mae_sites = nrow(r), n_mae_genes = length(unique(na.omit(r$gene_name))),
                    mae_for_alternative = sum(r$mae_for == "alternative"),
                    top = head(lapply(seq_len(nrow(r)), function(i) list(gene = r$gene_name[i], alt_fraction = round(r$alt_fraction[i], 2),
                                                                         padj = signif(r$padjust[i], 3), mae_for = r$mae_for[i])), 10))
             }))
write_json_file(summ, file.path(out, "mae_summary.json"))
write_step_provenance(run_dir, STEP, S$started, params[c("mae_min_coverage", "mae_allele_ratio", "mae_padj")],
                      packages = c("ggplot2", "GenomicRanges"), outputs = list.files(out, full.names = TRUE, recursive = FALSE),
                      notes = list(rho = rho))
log_info(sprintf("R05 finished: %d mono-allelic sites in the probands", nrow(res)))
