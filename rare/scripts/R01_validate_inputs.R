#!/usr/bin/env Rscript
# =============================================================================
# R01_validate_inputs.R  --  check the sample sheet and every input, decide which analyses can run
# =============================================================================
# Outputs (in <run_dir>/R01_validate_inputs/):
#   validation_report.json / .md   every check (pass / warning / fail) in plain language
#   samples_validated.csv          the sample sheet, roles in lower case, file paths resolved
#   counts_validated.csv.gz        gene counts of the sheet's samples (when counts_file is given)
#   genes.csv.gz                   gene table from the GTF (id, name, position, exonic length)
#   resolved_params.yaml           cohort size, probands, which analyses run (expression, splicing, MAE, variants)
# =============================================================================

REPO_ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "rare/scripts/x"), "..", ".."))
})
source(file.path(REPO_ROOT, "R", "utils.R"))
source(file.path(REPO_ROOT, "R", "gtf.R"))
source(file.path(REPO_ROOT, "rare", "R", "rare_utils.R"))

STEP <- "R01_validate_inputs"
S <- rare_step_start(STEP, "Rare-disease step R01: check the inputs.")
params <- S$params; run_dir <- S$run_dir; out <- S$out
log_info("Step R01: checking the sample sheet and inputs")
C <- make_checker(out, "Rare-disease input check")
check <- C$check
stop_here <- function(msg) { C$finish(); fail(msg) }

# ---- Sample sheet -----------------------------------------------------------------
ss_path <- resolve_path(params$sample_sheet)
if (is.null(ss_path) || !file.exists(ss_path)) {
  check("sample_sheet", "fail", "No sample sheet: set sample_sheet to a table with one row per RNA sample (sample_id, role, ...).")
  stop_here("No sample sheet.")
}
ss <- read_table_file(ss_path)
names(ss) <- tolower(names(ss))
alias <- c(sample = "sample_id", rna_id = "sample_id", id = "sample_id", status = "role", group = "role", family = "family_id")
for (a in names(alias)) if (a %in% names(ss) && !alias[[a]] %in% names(ss)) names(ss)[names(ss) == a] <- alias[[a]]
if (!all(c("sample_id", "role") %in% names(ss))) {
  check("sample_sheet_columns", "fail", "The sample sheet needs the columns sample_id and role (proband, affected, parent, sibling or control).")
  stop_here("Missing columns.")
}
ss$sample_id <- trimws(as.character(ss$sample_id))
ss$role <- tolower(trimws(as.character(ss$role)))
ss$role[ss$role %in% c("patient", "case", "index")] <- "proband"
ss$role[ss$role %in% c("mother", "father")] <- "parent"
ss$role[ss$role %in% c("unaffected", "reference", "healthy")] <- "control"
bad_role <- setdiff(unique(ss$role), ROLES)
if (length(bad_role)) {
  check("roles", "fail", sprintf("Unknown role(s) %s: use proband, affected, parent, sibling or control.", paste(bad_role, collapse = ", ")))
  stop_here("Bad roles.")
}
dup <- unique(ss$sample_id[duplicated(ss$sample_id)])
if (length(dup)) { check("unique_ids", "fail", paste("Repeated sample_id:", paste(dup, collapse = ", "))); stop_here("Duplicate IDs.") }
pro <- probands_of(ss)
if (!length(pro)) {
  check("probands", "fail", "No sample has role proband or affected: say which sample(s) are the patient(s).")
  stop_here("No proband.")
}
check("sample_sheet", "pass", sprintf("%d samples: %s.", nrow(ss), paste(sprintf("%d %s", as.integer(table(ss$role)), names(table(ss$role))), collapse = ", ")))
for (col in c("family_id", "sex", "batch", "bam", "allele_counts", "vcf", "hpo_terms")) if (!col %in% names(ss)) ss[[col]] <- NA
ss$sex <- tolower(as.character(ss$sex))
ss$sex[ss$sex %in% c("m", "male")] <- "male"; ss$sex[ss$sex %in% c("f", "female")] <- "female"
ss$sex[!ss$sex %in% c("male", "female")] <- NA
for (col in c("bam", "allele_counts", "vcf")) {
  v <- as.character(ss[[col]])
  v[is.na(v) | trimws(v) == ""] <- NA
  base <- dirname(params$original_inputs$sample_sheet %||% ss_path)   # relative paths: next to the original sheet
  v <- ifelse(is.na(v) | grepl("^/", v), v, file.path(base, v))
  ss[[col]] <- v
  given <- !is.na(v)
  if (any(given)) {
    missing <- given & !file.exists(v)
    if (any(missing)) check(paste0(col, "_files"), "fail", sprintf("%s file(s) not found: %s.", col, paste(basename(v[missing])[1:min(3, sum(missing))], collapse = ", ")))
    else check(paste0(col, "_files"), "pass", sprintf("%s given for %d of %d samples.", col, sum(given), nrow(ss)))
  }
}
if (any(vapply(C$checks, function(c) c$status == "fail", logical(1)))) stop_here("Missing files.")

# ---- Gene annotation ---------------------------------------------------------------
genes <- NULL
gtf <- resolve_path(params$gtf_file)
if (!is.null(gtf) && file.exists(gtf)) {
  genes <- gene_table_from_gtf(gtf)
  write_table(genes, file.path(out, "genes.csv.gz"))
  check("gtf", "pass", sprintf("GTF: %d genes with positions and exonic lengths.", nrow(genes)))
} else if (!is_blank(params$gtf_file)) {
  check("gtf", "fail", paste("GTF file not found:", params$gtf_file)); stop_here("No GTF.")
} else {
  check("gtf", "warning", "No GTF: genes are filtered by read counts instead of FPKM, variants cannot be placed near genes by position, and splice junctions are matched to genes only if the junction table names them.")
}

# ---- Counts --------------------------------------------------------------------------
n_cohort_expr <- 0L
cp <- resolve_path(params$counts_file)
if (!is.null(cp) && file.exists(cp)) {
  d <- read_table_file(cp)
  ids <- as.character(d[[1]])
  m <- as.matrix(d[, -1, drop = FALSE])
  missing <- setdiff(ss$sample_id, colnames(m))
  extra <- setdiff(colnames(m), ss$sample_id)
  if (length(missing)) {
    check("counts_samples", if (length(missing) == nrow(ss)) "fail" else "warning",
          sprintf("%d sheet sample(s) have no column in the counts table: %s. They are left out of R03.", length(missing), paste(head(missing, 5), collapse = ", ")))
    if (length(missing) == nrow(ss)) stop_here("No counts for any sample.")
  }
  if (length(extra)) check("counts_extra", "warning", sprintf("%d counts column(s) are not in the sample sheet and are not used: %s.", length(extra), paste(head(extra, 5), collapse = ", ")))
  m <- m[, intersect(ss$sample_id, colnames(m)), drop = FALSE]
  if (any(is.na(m)) || any(m < 0) || any(abs(m - round(m)) > 1e-6)) {
    check("counts_integer", "fail", "Counts must be whole, non-negative numbers (raw read counts, not TPM or normalised values).")
    stop_here("Counts are not raw counts.")
  }
  dup_g <- duplicated(ids)
  if (any(dup_g)) { check("gene_ids", "warning", sprintf("%d repeated gene IDs: the first is kept.", sum(dup_g))); m <- m[!dup_g, , drop = FALSE]; ids <- ids[!dup_g] }
  storage.mode(m) <- "integer"
  out_counts <- data.frame(gene_id = ids, m, check.names = FALSE)
  data.table::fwrite(out_counts, file.path(out, "counts_validated.csv.gz"))
  n_cohort_expr <- ncol(m)
  if (!is.null(genes)) {
    hit <- mean(!is.na(match_genes(ids, genes)))
    check("counts_vs_gtf", if (hit > 0.5) "pass" else "warning", sprintf("%.0f%% of the counted genes are in the GTF.", 100 * hit))
  }
  check("counts", "pass", sprintf("Counts: %d genes x %d samples; library sizes %s to %s reads.", nrow(m), ncol(m),
                                  format(min(colSums(m)), big.mark = ","), format(max(colSums(m)), big.mark = ",")))
}

# ---- Junction counts (FRASER) ------------------------------------------------------------
jp <- resolve_path(params$junction_counts_file); sp <- resolve_path(params$site_counts_file)
splice_source <- "none"
if (!is.null(jp) && file.exists(jp)) {
  hdr <- names(data.table::fread(jp, nrows = 1))
  need <- c("seqnames", "start", "end")
  miss_s <- setdiff(ss$sample_id, hdr)
  if (!all(need %in% hdr)) check("junction_counts", "fail", "The junction count table needs columns seqnames, start, end, strand and one column per sample (FRASER raw counts).")
  else if (length(miss_s) == nrow(ss)) check("junction_counts", "fail", "No sample of the sheet is a column of the junction count table.")
  else {
    splice_source <- if (!is.null(sp) && file.exists(sp)) "count_tables" else "junctions_only"
    check("junction_counts", if (length(miss_s)) "warning" else "pass",
          sprintf("Junction counts for %d samples%s.", nrow(ss) - length(miss_s),
                  if (splice_source == "junctions_only") "; no splice-site table, so intron retention is not measured" else " with splice-site counts"))
  }
} else if (all(!is.na(ss$bam))) {
  splice_source <- "bam"
  check("splicing_input", "pass", "BAM files for every sample: R04 counts split and non-split reads itself (FRASER).")
}
if (any(vapply(C$checks, function(c) c$status == "fail", logical(1)))) stop_here("Bad junction counts.")

# ---- Cohort size and which analyses run -----------------------------------------------------
minc <- as.integer(params$min_cohort); recc <- as.integer(params$recommended_cohort)
want <- function(x, avail) if (identical(x, "auto") || is.null(x)) avail else isTRUE(as.logical(x)) && avail
do_expr <- n_cohort_expr > 0 && n_cohort_expr >= minc
n_splice <- if (splice_source == "bam") nrow(ss) else if (splice_source != "none") length(intersect(ss$sample_id, names(data.table::fread(jp, nrows = 1)))) else 0
do_splice <- want(params$run_splicing, splice_source != "none") && n_splice >= minc
do_mae <- want(params$run_mae, any(!is.na(ss$allele_counts) & ss$role %in% c("proband", "affected")))
do_var <- any(!is.na(ss$vcf) & ss$role %in% c("proband", "affected"))
for (a in list(list("expression", n_cohort_expr, n_cohort_expr > 0), list("splicing", n_splice, splice_source != "none"))) {
  if (!a[[3]]) next
  if (a[[2]] < minc) check(paste0("cohort_", a[[1]]), "warning", sprintf("Only %d samples for %s outliers: at least %d are needed to learn what is normal, so %s outliers are not called. Add samples of the same tissue and protocol (public ones such as GTEx can serve).", a[[2]], a[[1]], minc, a[[1]]))
  else if (a[[2]] < recc) check(paste0("cohort_", a[[1]]), "warning", sprintf("%d samples for %s outliers: enough to run, but %d or more give more reliable calls.", a[[2]], a[[1]], recc))
  else check(paste0("cohort_", a[[1]]), "pass", sprintf("%d samples for %s outliers.", a[[2]], a[[1]]))
}
if (!do_expr && !do_splice && !do_mae && !do_var) {
  check("analyses", "fail", "Nothing can run: give gene counts for a cohort of at least min_cohort samples, junction counts or BAM files, allele counts, or a VCF for the proband.")
  stop_here("Nothing to run.")
}
cand <- as_list_param(params$candidate_genes)
cf <- resolve_path(params$candidate_genes_file)
if (!is.null(cf) && file.exists(cf)) cand <- unique(c(cand, trimws(readLines(cf, warn = FALSE))))
cand <- cand[nzchar(cand) & !startsWith(cand, "#")]
if (length(cand)) check("candidate_genes", "pass", sprintf("%d candidate genes from the phenotype are marked in the results.", length(cand)))
check("analyses", "pass", sprintf("Running: %s.", paste(c(if (do_expr) "expression outliers", if (do_splice) "splicing outliers",
                                                           if (do_mae) "mono-allelic expression", if (do_var) "variants near outlier genes"), collapse = ", ")))

ss_out <- ss[, c("sample_id", "role", "family_id", "sex", "batch", "bam", "allele_counts", "vcf", "hpo_terms",
                 setdiff(names(ss), c("sample_id", "role", "family_id", "sex", "batch", "bam", "allele_counts", "vcf", "hpo_terms")))]
write_table(ss_out, file.path(out, "samples_validated.csv"))
resolved <- list(n_samples = nrow(ss), n_cohort_expression = n_cohort_expr, n_cohort_splicing = n_splice,
                 probands = as.list(pro), splice_source = splice_source, has_gtf = !is.null(genes),
                 do_expression = do_expr, do_splicing = do_splice, do_mae = do_mae, do_variants = do_var,
                 candidate_genes = as.list(cand))
write_yaml_file(resolved, file.path(out, "resolved_params.yaml"), header = "Resolved by R01 from the inputs.")
overall <- C$finish()
write_step_provenance(run_dir, STEP, S$started, params[c("sample_sheet", "counts_file", "gtf_file", "min_cohort")],
                      inputs = c(ss_path, cp %||% character(0)), outputs = list.files(out, full.names = TRUE))
log_info("R01 finished: ", overall)
