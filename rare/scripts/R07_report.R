#!/usr/bin/env Rscript
# =============================================================================
# R07_report.R  --  the per-proband summary, methods text and an index of figures
# =============================================================================
# Outputs: report.md (cohort, QC flags, and per proband: the top candidates with their evidence),
#          methods.md (what was done, with the cutoffs used, for a paper or a clinical-research report),
#          figures_index.json (every figure with a one-line legend)
# =============================================================================

REPO_ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "rare/scripts/x"), "..", ".."))
})
source(file.path(REPO_ROOT, "R", "utils.R"))
source(file.path(REPO_ROOT, "rare", "R", "rare_utils.R"))

STEP <- "R07_report"
S <- rare_step_start(STEP, "Rare-disease step R07: report.")
params <- S$params; run_dir <- S$run_dir; out <- S$out
J <- function(step, f) read_json_file(file.path(run_dir, step, f))
qc <- J("R02_qc_identity", "qc_summary.json"); ex <- J("R03_expression_outliers", "expression_summary.json")
sp <- J("R04_splicing_outliers", "splicing_summary.json"); ma <- J("R05_monoallelic", "mae_summary.json")
ca <- J("R06_candidates", "candidates_summary.json")
pro <- unlist(params$probands)
L <- c("# Rare-disease RNA analysis", "",
       sprintf("Cohort: %d samples (%s). Probands: %s.", ca$cohort$samples,
               paste(sprintf("%s %s", unlist(ca$cohort$roles), names(ca$cohort$roles)), collapse = ", "), paste(pro, collapse = ", ")), "",
       "Analyses: " %||% "", "")
L[length(L) - 1] <- paste0("Analyses: ", paste(c(if (isTRUE(ex$ran)) sprintf("expression outliers (%d genes tested)", ex$genes_tested),
                                              if (isTRUE(sp$ran)) sprintf("splicing outliers (%d introns tested)", sp$introns_tested),
                                              if (isTRUE(ma$ran)) sprintf("mono-allelic expression (%d SNVs)", ma$sites_tested),
                                              if (isTRUE(ca$analyses$variants)) "rare variants near each gene"), collapse = "; "), ".")
flags <- c(if (length(qc$low_library)) paste("low library size:", paste(unlist(qc$low_library), collapse = ", ")),
           if (length(qc$sex_mismatch)) paste("sex in the RNA differs from the sheet:", paste(unlist(qc$sex_mismatch), collapse = ", ")),
           if (length(qc$pca_outliers)) paste("far from the cohort in PCA:", paste(unlist(qc$pca_outliers), collapse = ", ")),
           if (length(qc$identity_flags)) paste("DNA and RNA may not be the same person:", paste(unlist(qc$identity_flags), collapse = ", ")),
           if (length(ex$samples_with_too_many)) paste("unusually many expression outliers:", paste(unlist(ex$samples_with_too_many), collapse = ", ")))
L <- c(L, "## Quality and identity", "", if (length(flags)) paste0("- ", flags) else "- No sample was flagged.", "")
for (s in pro) {
  L <- c(L, paste0("## ", s), "")
  d <- file.path(run_dir, "R06_candidates", s, "candidates.csv")
  if (!file.exists(d)) { L <- c(L, "No RNA signal and no candidate-panel gene for this proband.", ""); next }
  t <- read_table_file(d)
  n2 <- sum(t$n_rna_signals >= 2)
  vn <- ca$per_proband[[s]]$variant_note
  if (!is.null(vn) && nzchar(vn)) L <- c(L, paste0("Note: ", vn, "."), "")
  L <- c(L, sprintf("%d genes with an RNA signal or in the panel; %d with two or more independent RNA signals.", nrow(t), n2), "",
         "| Rank | Gene | Expression | Splicing | Mono-allelic | Rare variants | Seen in others |", "|---|---|---|---|---|---|---|")
  t <- head(t, as.integer(params$n_top))
  dash <- function(x) ifelse(is.na(x) | x == "", "-", gsub("\\|", "/", x))
  L <- c(L, sprintf("| %d | %s%s | %s | %s | %s | %s | %s |", t$rank, t$gene, ifelse(t$candidate_panel, " (panel)", ""),
                    dash(t$expression), dash(t$splicing), dash(t$mae),
                    ifelse(is.na(t$rare_variants), "-", ifelse(t$rare_variants > 0, paste0(t$rare_variants, ": ", dash(t$variant_list)), "none")),
                    paste0(ifelse(!is.na(t$same_outlier_in_family) & t$same_outlier_in_family != "", paste0("family: ", t$same_outlier_in_family, "; "), ""),
                           ifelse(is.na(t$same_outlier_in_cohort), 0, t$same_outlier_in_cohort), " in cohort")), "")
}
L <- c(L, "## How to read this", "",
       "- An outlier is unusual compared with this cohort; it is evidence to review, not a diagnosis. Genes with two or more independent RNA signals, a rare variant nearby, and no similar signal in unaffected people are the strongest leads.",
       "- Confirm a candidate with an independent method (e.g. RT-PCR, Sanger sequencing, a second sample) before acting on it.", "")
writeLines(L, file.path(out, "report.md"))

M <- c("# Methods", "",
       sprintf("Rare-disease RNA analysis was run with the lab's RNA-seq code bank (rare module, version %s).", CODE_BANK_VERSION),
       if (isTRUE(ex$ran)) sprintf("Expression outliers were called with OUTRIDER (%s): genes with %s were tested; hidden confounders were controlled with an autoencoder of encoding dimension %d (%s); a gene was an outlier at a sample-wise FDR below %s.",
                                   pkg_versions("OUTRIDER")$OUTRIDER %||% "", ex$filter, as.integer(ex$encoding_dim),
                                   if (identical(params$encoding_dim, "auto")) "chosen by optimal hard thresholding" else "set by the user", params$outrider_padj),
       if (isTRUE(sp$ran)) sprintf("Splicing outliers were called with FRASER 2 (%s) on the Intron Jaccard Index (%s; introns with at least %s reads in one sample; encoding dimension %d); a gene was an outlier at a gene-level FDR below %s with an absolute change of at least %s and at least %s split reads.",
                                   pkg_versions("FRASER")$FRASER %||% "", switch(sp$source, bam = "reads counted from the BAM files", count_tables = "from split and non-split read counts",
                                   junctions_only = "from split reads only; intron retention was not assessed"), params$fraser_min_expression, as.integer(sp$encoding_dim),
                                   params$fraser_padj, params$fraser_delta_jaccard, params$fraser_min_reads),
       if (isTRUE(ma$ran)) sprintf("Mono-allelic expression was tested at heterozygous SNVs with at least %s reads, with a two-sided beta-binomial test against equal expression (over-dispersion estimated from all sites, rho = %.4f); a site was mono-allelic when one allele carried at least %.0f%% of reads at an FDR below %s.",
                                   params$mae_min_coverage, ma$overdispersion_rho, 100 * as.numeric(params$mae_allele_ratio), params$mae_padj),
       if (isTRUE(ca$analyses$variants)) sprintf("For each gene with an RNA signal, rare variants (population allele frequency at most %s, or absent from population databases) within %s kb of the gene were listed from the proband's VCF.",
                                                 params$max_population_af, params$cis_window_kb),
       "Genes were ranked by the number of independent RNA signals, membership of the phenotype-based candidate panel, the presence of a nearby rare variant, and the smallest p value.")
writeLines(M[nzchar(M)], file.path(out, "methods.md"))

figs <- list.files(run_dir, pattern = "\\.png$", recursive = TRUE)
legend_of <- function(f) {
  b <- basename(f)
  if (grepl("_volcano", b) && grepl("R03", f)) return("Expression outliers of one proband: z score against significance; orange = outlier.")
  if (grepl("_volcano", b) && grepl("R04", f)) return("Splicing outliers of one proband: change in Intron Jaccard Index against significance; orange = outlier.")
  if (grepl("_rank", b)) return("One gene across the cohort, samples ranked by normalised expression; orange = the proband.")
  if (grepl("_mae", b)) return("Allelic expression at heterozygous SNVs; coloured = mono-allelic.")
  switch(b, pca.png = "Cohort PCA; probands in orange.", library_sizes.png = "Reads per sample.",
         sex_check.png = "Sex from the RNA (XIST against Y genes), coloured by the sheet.",
         outliers_per_sample.png = "Number of outliers per sample.", "")
}
write_json_file(lapply(figs, function(f) list(file = f, legend = legend_of(f))), file.path(out, "figures_index.json"))
write_step_provenance(run_dir, STEP, S$started, params[c("n_top")], outputs = list.files(out, full.names = TRUE))
log_info("R07 finished: report.md and methods.md written")
