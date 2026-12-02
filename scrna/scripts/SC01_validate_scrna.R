#!/usr/bin/env Rscript
# =============================================================================
# SC01_validate_scrna.R  --  check the inputs and build one object of raw counts
# =============================================================================
# Reads every sample (10x folders / .h5 files in input_dir, or one Seurat /
# SingleCellExperiment .rds), checks them against the sample table and the
# chosen groups, and saves one Seurat object with the raw counts of all cells.
#
# Checks (validation_report.json): input, samples, sample table, groups,
# replicates (pseudobulk DE needs >= 2 samples per group), covariates, counts are
# raw integers, gene names, mitochondrial genes, cells per sample.
#
# Outputs (in <run_dir>/SC01_validate_scrna/): validation_report.json/.md,
# samples_validated.csv, cells_per_sample.csv, gene_ids.csv, resolved_params.yaml, sc.rds
# =============================================================================

REPO_ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "scrna/scripts/x"), "..", ".."))
})
source(file.path(REPO_ROOT, "R", "utils.R"))
source(file.path(REPO_ROOT, "scrna", "R", "scrna_utils.R"))
suppressPackageStartupMessages({ library(Matrix); library(Seurat) })

STEP <- "SC01_validate_scrna"
started <- Sys.time()
opt <- step_args()
if (is_blank(opt$run_dir)) fail("--run_dir is required.")
params <- load_scrna_params(opt$run_dir, use_resolved = FALSE)
run_dir <- params$run_dir
out_dir <- step_dir(run_dir, STEP)
log_info("Step SC01: checking the single-cell inputs (Seurat ", as.character(packageVersion("Seurat")), ")")

checks <- list()
check <- function(id, status, message) {
  checks[[length(checks) + 1]] <<- list(id = id, status = status, message = message)
  (if (status == "pass") log_info else log_warn)(sprintf("[%s] %s: %s", status, id, message))
}
finish <- function() {
  st <- vapply(checks, `[[`, "", "status")
  overall <- if (any(st == "fail")) "fail" else if (any(st == "warning")) "warning" else "pass"
  write_json_file(list(status = overall, n_fail = sum(st == "fail"), n_warning = sum(st == "warning"), checks = checks),
                  file.path(out_dir, "validation_report.json"))
  writeLines(c("# Single-cell input check", "", sprintf("Overall: **%s**", overall), "",
               vapply(checks, function(c) sprintf("- **%s** (%s): %s", c$id, c$status, c$message), "")),
             file.path(out_dir, "validation_report.md"))
  overall
}
stop_now <- function(msg) { finish(); fail(msg) }

cond <- params$condition; ref <- params$reference_level; test <- params$test_level
covs <- params$covariates

# ---- Read the counts --------------------------------------------------------------------------
in_dir <- resolve_path(params$input_dir); in_rds <- resolve_path(params$input_rds)
has_dir <- !is_blank(params$input_dir); has_rds <- !is_blank(params$input_rds)
if (has_dir == has_rds) {
  check("input", "fail", "Give exactly one of input_dir (10x output per sample) and input_rds (a Seurat or SingleCellExperiment object).")
  stop_now("No input.")
}
cell_meta <- NULL
gene_ids <- NULL
if (has_dir) {
  if (is.null(in_dir) || !dir.exists(in_dir)) { check("input", "fail", sprintf("input_dir was not found: %s", params$input_dir)); stop_now("No input_dir.") }
  entries <- list.files(in_dir, full.names = TRUE)
  entries <- entries[!startsWith(basename(entries), ".")]
  found <- lapply(entries, find_10x)
  names(found) <- sub("\\.h5$", "", basename(entries))
  found <- found[!vapply(found, is.null, logical(1))]
  if (!length(found)) {
    check("input", "fail", "No 10x sample found in input_dir: expected one folder (matrix.mtx(.gz), features.tsv(.gz), barcodes.tsv(.gz)) or one .h5 file per sample.")
    stop_now("No samples.")
  }
  check("input", "pass", sprintf("%d samples in input_dir (%s).", length(found), paste(unique(vapply(found, `[[`, "", "type")), collapse = ", ")))
  mats <- list()
  for (s in names(found)) {
    r <- tryCatch(read_10x(found[[s]]), error = function(e) e)
    if (inherits(r, "error")) { check("read_sample", "fail", sprintf("%s could not be read: %s", s, conditionMessage(r))); stop_now("Unreadable sample.") }
    m <- r$counts
    colnames(m) <- paste0(s, "_", colnames(m))
    mats[[s]] <- m
    if (is.null(gene_ids)) gene_ids <- r$ids
  }
  genes <- Reduce(union, lapply(mats, rownames))
  if (length(unique(vapply(mats, nrow, 1L))) > 1 || !all(vapply(mats, function(m) identical(rownames(m), rownames(mats[[1]])), logical(1)))) {
    check("genes", "warning", "The samples do not list the same genes (different references or Cell Ranger versions?); genes missing in a sample are counted as 0.")
    mats <- lapply(mats, function(m) { miss <- setdiff(genes, rownames(m)); if (length(miss)) m <- rbind(m, Matrix(0, length(miss), ncol(m), sparse = TRUE, dimnames = list(miss, colnames(m)))); m[genes, , drop = FALSE] })
  }
  counts <- do.call(cbind, mats)
  cell_sample <- rep(names(mats), vapply(mats, ncol, 1L))
} else {
  if (is.null(in_rds) || !file.exists(in_rds)) { check("input", "fail", sprintf("input_rds was not found: %s", params$input_rds)); stop_now("No input_rds.") }
  obj <- readRDS(in_rds)
  if (inherits(obj, "Seurat")) {
    counts <- SeuratObject::LayerData(obj, assay = SeuratObject::DefaultAssay(obj), layer = "counts")
    cell_meta <- obj[[]]
  } else if (inherits(obj, "SingleCellExperiment") || inherits(obj, "SummarizedExperiment")) {
    suppressPackageStartupMessages(library(SummarizedExperiment))
    if (!"counts" %in% assayNames(obj)) { check("input", "fail", "The object has no 'counts' assay (raw counts are needed)."); stop_now("No counts.") }
    counts <- assay(obj, "counts")
    cell_meta <- as.data.frame(colData(obj))
    rd <- as.data.frame(rowData(obj))
    idc <- intersect(c("ENSEMBL", "gene_id", "ID", "ensembl_id"), names(rd))
    if (length(idc)) gene_ids <- setNames(as.character(rd[[idc[1]]]), rownames(obj))
  } else {
    check("input", "fail", sprintf("input_rds holds a %s; a Seurat object or SingleCellExperiment is needed.", class(obj)[1])); stop_now("Wrong object.")
  }
  if (!inherits(counts, "dgCMatrix")) counts <- as(as(counts, "CsparseMatrix"), "dgCMatrix")
  sc_col <- params$sample_column
  if (!sc_col %in% names(cell_meta)) {
    check("sample_column", "fail", sprintf("No column '%s' in the cell metadata (columns: %s). Set sample_column.", sc_col, paste(names(cell_meta), collapse = ", ")))
    stop_now("No sample column.")
  }
  cell_sample <- as.character(cell_meta[[sc_col]])
  check("input", "pass", sprintf("%s with %d cells and %d genes; samples from column '%s'.", class(obj)[1], ncol(counts), nrow(counts), sc_col))
  rm(obj)
}
if (anyDuplicated(colnames(counts))) colnames(counts) <- make.unique(colnames(counts))
rownames(counts) <- make.unique(rownames(counts))

# ---- Raw integer counts? ------------------------------------------------------------------------
x <- counts@x
if (length(x) && (any(x < 0) || any(abs(x[seq_len(min(length(x), 1e6))] - round(x[seq_len(min(length(x), 1e6))])) > 1e-6))) {
  check("raw_counts", "fail", "The values are not whole non-negative numbers: these look like normalised or log values. The module needs raw UMI counts.")
  stop_now("Not raw counts.")
}
check("raw_counts", "pass", "Raw integer counts.")

# ---- Sample table ----------------------------------------------------------------------------
samples <- unique(cell_sample)
mf <- resolve_path(params$metadata_file)
if (!is_blank(params$metadata_file)) {
  if (is.null(mf) || !file.exists(mf)) { check("metadata_file", "fail", "The sample table was not found."); stop_now("No sample table.") }
  meta <- read_table_file(mf)
  names(meta)[1] <- "sample_id"
  meta[] <- lapply(meta, function(v) trimws(as.character(v)))
} else if (!is.null(cell_meta)) {
  cols <- intersect(c(cond, covs, setdiff(params$integration_by, "sample")), names(cell_meta))
  meta <- data.frame(sample_id = samples, stringsAsFactors = FALSE)
  for (cc in cols) {
    vals <- tapply(as.character(cell_meta[[cc]]), cell_sample, function(v) unique(v))
    if (any(lengths(vals) > 1)) { check("metadata", "fail", sprintf("Column '%s' differs between cells of the same sample: it is not a sample property.", cc)); stop_now("Bad metadata.") }
    meta[[cc]] <- unlist(vals[meta$sample_id])
  }
  check("metadata_file", "pass", sprintf("No sample table: sample properties (%s) taken from the cell metadata.", paste(cols, collapse = ", ")))
} else {
  check("metadata_file", "fail", "A sample table (metadata_file) is needed: first column = sample IDs, plus the condition column."); stop_now("No sample table.")
}
if (anyDuplicated(meta$sample_id)) { check("duplicate_samples", "fail", "Sample IDs are repeated in the sample table."); stop_now("Duplicate samples.") }
excl <- intersect(params$exclude_samples, meta$sample_id)
if (length(excl)) check("excluded_samples", "pass", paste("Left out:", paste(excl, collapse = ", ")))
no_meta <- setdiff(samples, meta$sample_id)
no_data <- setdiff(meta$sample_id, samples)
if (length(no_meta)) { check("samples", "fail", sprintf("Samples without a row in the sample table: %s.", paste(no_meta, collapse = ", "))); stop_now("Sample mismatch.") }
if (length(no_data)) {
  check("samples", "warning", sprintf("Rows of the sample table without data (ignored): %s.", paste(no_data, collapse = ", ")))
} else check("samples", "pass", sprintf("Every sample has a row in the sample table (%d).", length(samples)))
meta <- meta[meta$sample_id %in% samples & !meta$sample_id %in% excl, , drop = FALSE]

# ---- Groups, replicates, covariates ----------------------------------------------------------
if (!cond %in% names(meta)) { check("condition_column", "fail", sprintf("No column '%s' in the sample table (columns: %s).", cond, paste(names(meta)[-1], collapse = ", "))); stop_now("No condition column.") }
lv <- unique(meta[[cond]])
for (k in c("reference_level", "test_level")) {
  v <- params[[k]]
  if (is_blank(v) || !v %in% lv) { check(k, "fail", sprintf("%s '%s' is not a value of '%s' (values: %s).", k, v %||% "", cond, paste(lv, collapse = ", "))); stop_now(paste("Bad", k)) }
}
if (identical(ref, test)) { check("groups", "fail", "reference_level and test_level are the same."); stop_now("Same groups.") }
other <- setdiff(lv, c(ref, test))
if (length(other)) check("groups", "pass", sprintf("Samples of other groups (%s) are kept for QC, clusters and cell types; only %s and %s are compared.",
                                                  paste(other, collapse = ", "), test, ref))
n_ref <- sum(meta[[cond]] == ref); n_test <- sum(meta[[cond]] == test)
if (min(n_ref, n_test) >= 2) {
  check("replicates", "pass", sprintf("%s: %d samples, %s: %d samples: enough for pseudobulk DE and the composition test.", ref, n_ref, test, n_test))
} else {
  check("replicates", "warning", sprintf("%s: %d samples, %s: %d samples. Pseudobulk DE and the composition test need at least 2 samples (biological replicates) per group: they will be skipped. Cells are not replicates.",
                                         ref, n_ref, test, n_test))
}
for (cv in covs) {
  if (!cv %in% names(meta)) { check("covariates", "fail", sprintf("Covariate '%s' is not a column of the sample table.", cv)); stop_now("Bad covariate.") }
  tab <- table(meta[[cv]][meta[[cond]] %in% c(ref, test)], meta[[cond]][meta[[cond]] %in% c(ref, test)])
  if (all(rowSums(tab > 0) == 1)) { check("covariates", "fail", sprintf("Covariate '%s' is confounded with %s: each of its values occurs in one group only.", cv, cond)); stop_now("Confounded covariate.") }
}
if (length(covs)) check("covariates", "pass", sprintf("Pseudobulk design: ~ %s + %s.", paste(covs, collapse = " + "), cond))

# ---- Cells and genes ----------------------------------------------------------------------------
keep_cells <- cell_sample %in% meta$sample_id
counts <- counts[, keep_cells, drop = FALSE]; cell_sample <- cell_sample[keep_cells]
if (!is.null(cell_meta)) cell_meta <- cell_meta[keep_cells, , drop = FALSE]
cps <- table(factor(cell_sample, levels = meta$sample_id))
low <- names(cps)[cps < params$min_cells_per_sample]
check("cells_per_sample", if (length(low)) "warning" else "pass",
      if (length(low)) sprintf("Few cells before QC (< %d): %s.", params$min_cells_per_sample, paste(sprintf("%s (%d)", low, cps[low]), collapse = ", "))
      else sprintf("%d to %d cells per sample before QC (%d in total).", min(cps), max(cps), sum(cps)))

g <- rownames(counts)
mito_pattern <- if (sum(grepl("^MT-", g)) >= 5) "^MT-" else if (sum(grepl("^mt-", g)) >= 5) "^mt-" else if (sum(grepl("^(MT|mt)[-.]", g)) >= 5) "^(MT|mt)[-.]" else NA
organism <- params$organism %||% "auto"
if (organism == "auto") organism <- if (identical(mito_pattern, "^MT-")) "human" else if (identical(mito_pattern, "^mt-")) "mouse" else
  if (mean(grepl("^ENSMUSG", head(gene_ids, 500)), na.rm = TRUE) > 0.5) "mouse" else if (mean(grepl("^ENSG\\d", head(gene_ids, 500)), na.rm = TRUE) > 0.5) "human" else "other"
if (mean(grepl("^ENS[A-Z]*G\\d", head(g, 1000))) > 0.5) {
  check("gene_names", "warning", "Genes are named by Ensembl IDs, not symbols: mitochondrial genes, marker genes and the cell-type references are matched by symbol.")
} else check("gene_names", "pass", sprintf("%d genes named by symbol; organism: %s.", length(g), organism))
if (is.na(mito_pattern)) {
  check("mito_genes", "warning", "No mitochondrial genes found (names starting MT- or mt-): the % mitochondrial filter is skipped.")
} else check("mito_genes", "pass", sprintf("%d mitochondrial genes (%s).", sum(grepl(mito_pattern, g)), mito_pattern))

if (finish() == "fail") fail("The input check failed.")

# ---- The object -----------------------------------------------------------------------------------
md <- data.frame(row.names = colnames(counts), sample = cell_sample, stringsAsFactors = FALSE)
for (cc in setdiff(names(meta), "sample_id")) md[[cc]] <- meta[[cc]][match(cell_sample, meta$sample_id)]
obj <- CreateSeuratObject(counts = counts, meta.data = md, project = params$run_name %||% "scrna", min.cells = 0, min.features = 0)
save_sc(obj, run_dir, STEP)
write_table(meta, file.path(out_dir, "samples_validated.csv"))
write_table(data.frame(sample_id = names(cps), cells = as.integer(cps), condition = meta[[cond]][match(names(cps), meta$sample_id)]),
            file.path(out_dir, "cells_per_sample.csv"))
write_table(data.frame(gene = rownames(counts), gene_id = unname(gene_ids[rownames(counts)] %||% NA)), file.path(out_dir, "gene_ids.csv"))

n_min <- min(n_ref, n_test)
write_yaml_file(list(reference_level = ref, test_level = test, organism = organism, mito_pattern = if (is.na(mito_pattern)) NULL else mito_pattern,
                     n_samples = nrow(meta), n_cells_input = ncol(counts), n_genes = nrow(counts),
                     group_sizes = setNames(list(n_ref, n_test), c(ref, test)),
                     de_possible = n_min >= params$pb_min_samples,
                     min_samples = if (is.null(params$min_samples)) n_min else params$min_samples,
                     design_formula = paste("~", paste(c(covs, cond), collapse = " + "))),
                file.path(out_dir, "resolved_params.yaml"), header = "Values used by all later single-cell steps (filled in by SC01).")
write_step_provenance(run_dir, STEP, started, params_used = params[c("input_dir", "input_rds", "sample_column", "condition", "reference_level",
                                                                     "test_level", "covariates", "exclude_samples")],
                      packages = c("Seurat", "SeuratObject", "Matrix"), inputs = c(mf %||% character(0), in_rds %||% character(0)),
                      outputs = list.files(out_dir))
log_info(sprintf("Step SC01 done: %d samples, %d cells, %d genes.", nrow(meta), ncol(counts), nrow(counts)))
