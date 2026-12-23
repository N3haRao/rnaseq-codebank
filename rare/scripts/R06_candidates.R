#!/usr/bin/env Rscript
# =============================================================================
# R06_candidates.R  --  one ranked list of candidate genes per proband
# =============================================================================
# For each proband, every gene with an RNA signal (expression outlier R03, splicing outlier R04, mono-allelic
# expression R05) or in the candidate panel, with:
#   * the rare variants of the proband's VCF in or near the gene (population AF <= max_population_af, within
#     cis_window_kb): the DNA side of "RNA-first, cis" (Tier 1 of the lab's plan)
#   * whether the same outlier is seen in family members or in many cohort samples (a signal shared by
#     unaffected people is less likely to cause the disease)
# Ranked by: number of independent RNA signals (mono-allelic expression seen in >= 10% of the cohort does not
# count), then candidate-panel genes, then genes with a rare variant,
# then the strongest p value. This is a list to review, not a diagnosis.
# Outputs: <proband>/candidates.csv, candidates_all.csv, candidates_summary.json
# =============================================================================

REPO_ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "rare/scripts/x"), "..", ".."))
})
source(file.path(REPO_ROOT, "R", "utils.R"))
source(file.path(REPO_ROOT, "rare", "R", "rare_utils.R"))

STEP <- "R06_candidates"
S <- rare_step_start(STEP, "Rare-disease step R06: candidate genes per proband.")
params <- S$params; run_dir <- S$run_dir; out <- S$out
samples <- read_rare_samples(run_dir)
gp <- file.path(run_dir, "R01_validate_inputs", "genes.csv.gz")
genes <- if (file.exists(gp)) read_table_file(gp) else NULL
pro <- unlist(params$probands)
cand <- unlist(params$candidate_genes)
rd <- function(...) { p <- file.path(run_dir, ...); if (file.exists(p)) read_table_file(p) else NULL }
expr <- rd("R03_expression_outliers", "outliers.csv")
spl <- rd("R04_splicing_outliers", "outliers.csv")
mae <- rd("R05_monoallelic", "mae_results.csv")
split_genes <- function(x) unlist(strsplit(ifelse(is.na(x), "", as.character(x)), ";"))
win <- as.numeric(params$cis_window_kb) * 1000
maxaf <- as.numeric(params$max_population_af)
family_of <- function(s) { f <- samples$family_id[samples$sample_id == s]; if (is.na(f) || f == "") character(0) else setdiff(samples$sample_id[samples$family_id %in% f], s) }
n_cohort <- nrow(samples)

all_rows <- list()
af_note <- list()
for (s in pro) {
  rows <- list()
  add <- function(g, field, value) {
    for (x in g[nzchar(g)]) { rows[[x]] <<- modifyList(rows[[x]] %||% list(gene = x), setNames(list(value), field)) }
  }
  if (!is.null(expr)) { e <- expr[expr$sampleID == s, ]; for (i in seq_len(nrow(e))) add(e$gene_name[i], "expression",
    list(text = sprintf("%s (z %.1f, FDR %.2g)", e$direction[i], e$zScore[i], e$padjust[i]), p = e$pValue[i])) }
  if (!is.null(spl) && nrow(spl)) { x <- spl[spl$sampleID == s, ]; for (i in seq_len(nrow(x))) add(split_genes(x$gene_name[i]), "splicing",
    list(text = sprintf("%s, change %.2f, FDR %.2g", x$intron[i], x$deltaPsi[i], x$padjust[i]), p = x$pValue[i])) }
  if (!is.null(mae) && nrow(mae)) { x <- mae[mae$sample_id == s, ]; for (i in seq_len(nrow(x))) add(split_genes(x$gene_name[i]), "mae",
    list(text = sprintf("%s allele %.0f%% (FDR %.2g)%s", if (x$mae_for[i] == "alternative") "alt" else "ref", 100 * max(x$alt_fraction[i], 1 - x$alt_fraction[i]),
                        x$padjust[i], if (!is.na(x$cohort_mae_fraction[i]) && x$cohort_mae_fraction[i] >= 0.1) sprintf("; MAE in %.0f%% of cohort", 100 * x$cohort_mae_fraction[i]) else ""),
         p = x$pValue[i], common = !is.na(x$cohort_mae_fraction[i]) && x$cohort_mae_fraction[i] >= 0.1)) }
  for (g in cand) if (is.null(rows[[g]])) rows[[g]] <- list(gene = g)
  if (!length(rows)) next
  d <- data.frame(proband = s, gene = names(rows), stringsAsFactors = FALSE)
  get <- function(f, k) vapply(rows, function(r) if (is.null(r[[f]])) NA_character_ else as.character(r[[f]][[k]]), "")
  d$expression <- get("expression", "text"); d$splicing <- get("splicing", "text"); d$mae <- get("mae", "text")
  # mono-allelic expression that is common in the cohort (imprinting, X-inactivation) is shown but not counted
  mae_common <- vapply(rows, function(r) isTRUE(r$mae$common), TRUE)
  d$mae_common_in_cohort <- mae_common
  d$n_rna_signals <- (!is.na(d$expression)) + (!is.na(d$splicing)) + (!is.na(d$mae) & !mae_common)
  d$min_p <- suppressWarnings(pmin(as.numeric(get("expression", "p")), as.numeric(get("splicing", "p")), as.numeric(get("mae", "p")), na.rm = TRUE))
  d$candidate_panel <- toupper(d$gene) %in% toupper(cand)
  # shared with family or cohort
  shared <- function(tab, idcol, gcol) {
    if (is.null(tab) || !nrow(tab)) return(rep(list(character(0)), nrow(d)))
    lapply(d$gene, function(g) unique(tab[[idcol]][vapply(strsplit(ifelse(is.na(tab[[gcol]]), "", tab[[gcol]]), ";"), function(z) g %in% z, TRUE) & tab[[idcol]] != s]))
  }
  sh <- Map(function(a, b) unique(c(a, b)), shared(expr, "sampleID", "gene_name"), shared(spl, "sampleID", "gene_name"))
  fam <- family_of(s)
  d$same_outlier_in_family <- vapply(sh, function(z) paste(intersect(z, fam), collapse = ";"), "")
  d$same_outlier_in_cohort <- vapply(sh, function(z) length(setdiff(z, fam)), 1L)
  # rare variants near the gene
  d$rare_variants <- NA_integer_; d$variant_list <- NA_character_
  vcf <- samples$vcf[samples$sample_id == s]
  if (!is.na(vcf) && !is.null(genes)) {
    v <- read_vcf_simple(vcf, s)
    v <- v[!is.na(v$gt) & grepl("1", v$gt) & (v$filter %in% c("PASS", ".", "")), ]
    v$af <- population_af(v$info, unlist(params$af_info_keys))
    af_note[[s]] <- if (all(is.na(v$af))) "the VCF has no population allele frequencies (INFO keys af_info_keys): variants are not filtered by frequency" else ""
    if (nzchar(af_note[[s]])) log_warn(s, ": ", af_note[[s]])
    v <- v[is.na(v$af) | v$af <= maxaf, ]
    k <- match(toupper(d$gene), toupper(genes$gene_name))
    for (i in which(!is.na(k))) {
      g <- genes[k[i], ]
      chrs <- c(g$chr, sub("^chr", "", g$chr), paste0("chr", g$chr))
      hit <- v[v$chr %in% chrs & v$pos >= g$start - win & v$pos <= g$end + win, ]
      d$rare_variants[i] <- nrow(hit)
      if (nrow(hit)) d$variant_list[i] <- paste(head(sprintf("%s:%d %s>%s %s%s%s", hit$chr, hit$pos, hit$ref, hit$alt, hit$gt,
                                                          ifelse(hit$pos >= g$start & hit$pos <= g$end, " (in gene)", " (nearby)"),
                                                          ifelse(is.na(hit$af), "", sprintf(" AF %.2g", hit$af))), 5), collapse = "; ")
    }
  }
  d <- d[order(-d$n_rna_signals, -d$candidate_panel, -(!is.na(d$rare_variants) & d$rare_variants > 0), d$min_p, na.last = TRUE), ]
  d$rank <- seq_len(nrow(d))
  dir.create(file.path(out, s), showWarnings = FALSE)
  write_table(d, file.path(out, s, "candidates.csv"))
  all_rows[[s]] <- d
}
allc <- if (length(all_rows)) do.call(rbind, all_rows) else data.frame()
write_table(allc, file.path(out, "candidates_all.csv"))
ran <- function(step, f) { j <- read_json_file(file.path(run_dir, step, f)); isTRUE(j$ran) }
summ <- list(
  cohort = list(samples = nrow(samples), roles = as.list(table(samples$role))),
  probands = as.list(pro),
  analyses = list(expression = ran("R03_expression_outliers", "expression_summary.json"),
                  splicing = ran("R04_splicing_outliers", "splicing_summary.json"),
                  mae = ran("R05_monoallelic", "mae_summary.json"), variants = isTRUE(params$do_variants)),
  per_proband = lapply(setNames(pro, pro), function(s) {
    d <- all_rows[[s]]
    if (is.null(d)) return(list(n_candidates = 0, top = list()))
    list(n_candidates = nrow(d), with_two_or_more_signals = sum(d$n_rna_signals >= 2), variant_note = af_note[[s]] %||% "",
         top = head(lapply(seq_len(nrow(d)), function(i) list(gene = d$gene[i], signals = d$n_rna_signals[i],
                    expression = d$expression[i], splicing = d$splicing[i], mae = d$mae[i], rare_variants = d$rare_variants[i],
                    candidate_panel = d$candidate_panel[i])), 10))
  }))
write_json_file(summ, file.path(out, "candidates_summary.json"))
write_step_provenance(run_dir, STEP, S$started, params[c("cis_window_kb", "max_population_af", "af_info_keys")],
                      outputs = list.files(out, full.names = TRUE, recursive = TRUE))
log_info(sprintf("R06 finished: %s", paste(vapply(pro, function(s) sprintf("%s %d candidates", s, NROW(all_rows[[s]])), ""), collapse = ", ")))
