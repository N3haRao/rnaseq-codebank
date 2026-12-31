#!/usr/bin/env Rscript
# =============================================================================
# run_scrna.R  --  single-cell RNA-seq: cells, cell types, composition, pseudobulk DE (one run)
# =============================================================================
# The entry point of the single-cell module, built like scripts/run_pipeline.R:
#   1. creates a run folder  runs/<YYYYmmdd-HHMMSS>_<run_name>/
#   2. merges parameters (scrna defaults < --config < --based_on run < flags)
#   3. runs SC01-SC10, each in its own R process with its own log
#        SC01 check the inputs; one Seurat object of raw counts
#        SC02 cell QC (per-sample limits)            SC03 doublets (scDblFinder)
#        SC04 normalisation, PCA, Harmony            SC05 clusters and UMAP
#        SC06 marker genes per cluster               SC07 cell types (SingleR)
#        SC08 cell-type composition (propeller)      SC09 pseudobulk DE per cell type (DESeq2, R/deseq.R)
#        SC10 methods text
#   4. writes provenance.json and run_summary.json
#
# Usage
#   Rscript scrna/scripts/run_scrna.R --input_dir cellranger_outs/ --metadata_file samples.csv \
#       --condition treatment --reference_level ctrl --test_level stim --set "covariates=[donor]"
#   Rscript scrna/scripts/run_scrna.R --input_rds sce.rds --sample_column sample --condition stim ...
#   Rscript scrna/scripts/run_scrna.R --based_on runs/<run> --set "cluster_resolution=0.8" --steps 5-10
#
# Software: scrna/install/install_scrna.sh (R with Seurat, scDblFinder, harmony, SingleR, speckle, DESeq2).
# Exit code: 0 = critical steps passed, 1 = a critical step failed.
# =============================================================================

REPO_ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "scrna/scripts/x"), "..", ".."))
})
source(file.path(REPO_ROOT, "R", "utils.R"))
source(file.path(REPO_ROOT, "scrna", "R", "scrna_utils.R"))
suppressPackageStartupMessages(library(optparse))

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character", help = "Run config YAML (values that differ from scrna/config/default_params.yaml)"),
  make_option("--based_on", type = "character", help = "Start from the parameters of an earlier scrna run folder"),
  make_option("--runs_dir", type = "character", help = "Where run folders are created (default: <repo>/runs)"),
  make_option("--run_name", type = "character", help = "Short label for the run folder name"),
  make_option("--steps", type = "character", default = "1-15", help = "Steps to run, e.g. 1-15, 1-10 or 11-15 [default %default]"),
  make_option("--set", type = "character", help = "Overrides, e.g. \"cluster_resolution=0.8;covariates=[donor]\""),
  make_option("--input_dir", type = "character", help = "Folder with one 10x output (folder or .h5) per sample, named by sample ID"),
  make_option("--fastq_dir", type = "character", help = "Alternative: raw reads, <sample>_S1_L001_R1_001.fastq.gz / _R2_ (STARsolo, step SC00)"),
  make_option("--input_rds", type = "character", help = "Alternative: a Seurat object or SingleCellExperiment (.rds) with raw counts"),
  make_option("--sample_column", type = "character", help = "input_rds: cell-metadata column with the sample of each cell"),
  make_option("--metadata_file", type = "character", help = "Sample table (first column = sample IDs)"),
  make_option("--condition", type = "character", help = "Sample-table column with the groups"),
  make_option("--reference_level", type = "character", help = "Control / baseline group"),
  make_option("--test_level", type = "character", help = "Group compared to the reference")
), description = "Single-cell RNA-seq: QC, doublets, clusters, cell types, composition and pseudobulk DE."))

steps <- local({
  s <- gsub(" ", "", opt$steps)
  n <- unlist(lapply(strsplit(s, ",")[[1]], function(p) if (grepl("-", p)) { r <- as.integer(strsplit(p, "-")[[1]]); seq(r[1], r[2]) } else as.integer(p)))
  n <- sort(unique(n))
  if (any(is.na(n)) || any(n < 1 | n > length(SCRNA_STEPS))) stop("--steps must use numbers 1 to ", length(SCRNA_STEPS))
  n
})

# ---- Parameters -------------------------------------------------------------------
defaults <- load_scrna_defaults()
params <- defaults
if (!is.null(opt$based_on)) {
  base <- file.path(opt$based_on, "params.yaml")
  if (!file.exists(base)) stop("--based_on folder has no params.yaml: ", opt$based_on)
  params <- modifyList(params, yaml::read_yaml(base))
  params$based_on <- basename(normalizePath(opt$based_on))
}
if (!is.null(opt$config)) {
  cfg <- resolve_path(opt$config)
  if (!file.exists(cfg)) stop("Config file not found: ", opt$config)
  params <- modifyList(params, yaml::read_yaml(cfg) %||% list())
}
cli <- opt[intersect(c("input_dir", "fastq_dir", "input_rds", "sample_column", "metadata_file", "condition", "reference_level", "test_level", "run_name"), names(opt))]
params <- modifyList(params, c(cli[!vapply(cli, is.null, logical(1))], parse_set_string(opt$set)))
for (k in SCRNA_LIST_PARAMS) if (k %in% names(params)) params[[k]] <- as_list_param(params[[k]])
unknown <- setdiff(names(params), c(names(defaults), "based_on"))
if (length(unknown)) log_warn("Unknown parameter(s) ignored (typo?): ", paste(unknown, collapse = ", "))

# ---- Run folder ----------------------------------------------------------------------------
for (k in c("input_dir", "fastq_dir", "input_rds", "metadata_file", "annotation_reference_file", "genome_fasta", "gtf", "star_index",
           "barcode_whitelist", "bulk_counts_file", "bulk_metadata_file")) {
  p <- resolve_path(params[[k]])
  if (!is.null(p) && file.exists(p)) params[[k]] <- normalizePath(p)
}
runs_dir <- opt$runs_dir %||% file.path(REPO_ROOT, "runs")
dir.create(runs_dir, showWarnings = FALSE, recursive = TRUE)
run_dir <- file.path(normalizePath(runs_dir), paste0(format(Sys.time(), "%Y%m%d-%H%M%S"), "_", make.names(params$run_name %||% "scrna")))
while (dir.exists(run_dir)) { Sys.sleep(1); run_dir <- paste0(run_dir, "b") }
dir.create(file.path(run_dir, "inputs"), recursive = TRUE)
dir.create(file.path(run_dir, "logs"))
if (!is.null(params$metadata_file) && file.exists(params$metadata_file)) {
  invisible(file.copy(params$metadata_file, file.path(run_dir, "inputs", basename(params$metadata_file))))
}
write_yaml_file(params, file.path(run_dir, "params.yaml"),
                header = c("Parameters requested for this single-cell run (defaults + config + overrides).",
                           "Step SC01 fills in the rest: see SC01_validate_scrna/resolved_params.yaml"))
log_info("New single-cell run: ", run_dir)

# A rerun that starts after step 1 (--based_on <run> --steps 5-10) takes the earlier steps' folders from that run.
if (min(steps) > 1) {
  if (is.null(opt$based_on)) stop("--steps starting after 1 needs --based_on <earlier run> (its earlier steps are reused).")
  first <- min(steps)
  for (st in SCRNA_STEPS[seq_len(first - 1)]) {
    src <- file.path(opt$based_on, st$name)
    if (!dir.exists(src)) {
      if (st$critical) stop("--based_on run has no ", st$name, " folder.")
      next                                     # an optional step the earlier run did not complete
    }
    invisible(file.copy(src, run_dir, recursive = TRUE))
    pv <- file.path(opt$based_on, "provenance", paste0(st$name, ".json"))
    if (file.exists(pv)) { dir.create(file.path(run_dir, "provenance"), showWarnings = FALSE); invisible(file.copy(pv, file.path(run_dir, "provenance"))) }
  }
  have <- file.exists(file.path(run_dir, vapply(SCRNA_STEPS[seq_len(first - 1)], `[[`, "", "name"), "sc.rds"))
  if (!any(have)) stop("The --based_on run kept no Seurat object before step ", first, " (keep_objects: final keeps only SC07's). ",
                       "Rerun from step 1, or from step 8 to change composition / pseudobulk settings; set keep_objects: all to rerun from any step.")
  needed <- max(which(have))
  # the reads step of the earlier run (large: linked, not copied)
  if (dir.exists(file.path(opt$based_on, "SC00_reads"))) file.symlink(normalizePath(file.path(opt$based_on, "SC00_reads")), file.path(run_dir, "SC00_reads"))
  log_info(sprintf("Steps 1-%d reused from %s (Seurat object of %s).", first - 1, basename(opt$based_on), SCRNA_STEPS[[needed]]$name))
}

# ---- Steps --------------------------------------------------------------------------
rscript <- file.path(R.home("bin"), "Rscript")
records <- list()
overall <- "success"
from_reads <- min(steps) == 1 && !is.null(params$fastq_dir) && is.null(params$input_dir) && is.null(params$input_rds)
for (i in c(if (from_reads) 0L, steps)) {
  st <- if (i == 0L) SCRNA_READS_STEP else SCRNA_STEPS[[i]]
  log_file <- file.path(run_dir, "logs", paste0(st$name, ".log"))
  log_info(sprintf("Step %d/%d: %s ...", i, length(SCRNA_STEPS), st$name))
  if (i == 1L && from_reads) {   # SC01 reads the counts STARsolo wrote
    params$input_dir <- file.path(run_dir, "SC00_reads", "counts")
    write_yaml_file(params, file.path(run_dir, "params.yaml"),
                    header = c("Parameters requested for this single-cell run (defaults + config + overrides).",
                               "input_dir: the counts of step SC00 (STARsolo). Step SC01 fills in the rest: see SC01_validate_scrna/resolved_params.yaml"))
  }
  t0 <- Sys.time()
  code <- system(paste(shQuote(rscript), shQuote(file.path(SCRNA_ROOT, "scripts", paste0(st$name, ".R"))), "--run_dir", shQuote(run_dir),
                       ">", shQuote(log_file), "2>&1"))
  secs <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
  ok <- identical(as.integer(code), 0L)
  records[[st$name]] <- list(status = if (ok) "success" else "failed", exit_code = code, seconds = secs,
                             critical = st$critical, log = file.path("logs", basename(log_file)))
  if (ok) {
    log_info(sprintf("  done in %.1f s", secs))
  } else {
    log_msg(sprintf("  FAILED (exit code %s). Last lines of %s:", code, log_file), level = "ERROR")
    cat(paste0("    | ", tail(readLines(log_file, warn = FALSE), 15), "\n"), sep = "")
    if (st$critical) { overall <- "failed"; break }
    overall <- "success_with_errors"
  }
}

# ---- Provenance and summary ------------------------------------------------------------
git <- function(...) tryCatch(suppressWarnings(system2("git", c("-C", shQuote(REPO_ROOT), ...), stdout = TRUE, stderr = FALSE)),
                              error = function(e) character(0))
commit <- git("rev-parse", "HEAD")
code_bank <- list(version = CODE_BANK_VERSION, module = "scrna",
                  commit = if (length(commit) && is.null(attr(commit, "status"))) commit[1] else NULL,
                  uncommitted_changes = length(git("status", "--porcelain", "--untracked-files=no")) > 0)
resolved_path <- file.path(run_dir, "SC01_validate_scrna", "resolved_params.yaml")
all_pkgs <- list()
for (s in names(records)) {
  p <- read_json_file(file.path(run_dir, "provenance", paste0(s, ".json")))
  if (!is.null(p$packages)) all_pkgs <- modifyList(all_pkgs, as.list(p$packages))
}
write_json_file(list(
  run_id = basename(run_dir), module = "scrna", status = overall, finished = timestamp_now(),
  code_bank = code_bank, r_version = R.version.string, platform = R.version$platform, packages = all_pkgs,
  parameters_requested = yaml::read_yaml(file.path(run_dir, "params.yaml")),
  parameters_resolved = if (file.exists(resolved_path)) yaml::read_yaml(resolved_path) else NULL,
  input_md5 = md5_of(list.files(file.path(run_dir, "inputs"), full.names = TRUE, recursive = TRUE)),
  steps = records,
  rerun_command = sprintf("Rscript scrna/scripts/run_scrna.R --based_on runs/%s", basename(run_dir))
), file.path(run_dir, "provenance.json"))

j <- function(step, file) read_json_file(file.path(run_dir, step, file))
val <- j("SC01_validate_scrna", "validation_report.json"); qc <- j("SC02_cell_qc", "qc_summary.json")
db <- j("SC03_doublets", "doublet_summary.json"); cl <- j("SC05_clusters", "cluster_summary.json")
ct <- j("SC07_cell_types", "cell_type_summary.json"); co <- j("SC08_composition", "composition_summary.json")
pb <- j("SC09_pseudobulk_de", "pseudobulk_summary.json")
warn <- if (!is.null(val) && length(val$checks)) {
  ch <- val$checks
  ch <- ch[ch$status %in% c("warning", "fail"), , drop = FALSE]
  if (NROW(ch)) as.list(paste0("[validation:", ch$id, "] ", ch$message)) else list()
} else list()
if (!is.null(qc) && NROW(qc$flags)) warn <- c(warn, as.list(paste0("[SC02_cell_qc] ", qc$flags$message)))
if (!is.null(cl) && NROW(cl$flags)) warn <- c(warn, as.list(paste0("[SC05_clusters] ", cl$flags$message)))
if (!is.null(pb) && length(pb$not_tested)) warn <- c(warn, as.list(sprintf("[SC09_pseudobulk_de] %s not tested: %s", names(pb$not_tested), unlist(pb$not_tested))))
de <- if (isTRUE(pb$tested)) lapply(pb$cell_types, function(x) x[c("n_cells", "n_significant", "n_up", "n_down")]) else NULL
write_json_file(list(
  run_id = basename(run_dir), module = "scrna", status = overall, steps = lapply(records, `[[`, "status"),
  comparison = sprintf("%s vs %s", params$test_level, params$reference_level),
  cells = list(input = qc$cells_before, after_qc = qc$cells_after, doublets = db$n_doublets,
               final = if (!is.null(ct)) sum(unlist(ct$cells_per_type)) else NULL),
  n_clusters = cl$n_clusters, cell_types = ct$cells_per_type, cell_type_reference = ct$reference,
  composition = co[intersect(c("tested", "reason", "n_significant", "significant"), names(co))],
  pseudobulk_de = if (!is.null(pb)) list(tested = pb$tested, reason = pb$reason, significance_rule = pb$significance_rule, cell_types = de) else NULL,
  warnings = warn
), file.path(run_dir, "run_summary.json"))

# ---- Disk: keep only the last Seurat object -------------------------------------------------
if (overall != "failed" && identical(params$keep_objects %||% "final", "final")) {
  objs <- file.path(run_dir, vapply(SCRNA_STEPS, `[[`, "", "name"), "sc.rds")
  objs <- objs[file.exists(objs)]
  if (length(objs) > 1) { unlink(head(objs, -1)); log_info("Kept the last Seurat object only: ", basename(dirname(tail(objs, 1))), "/sc.rds") }
}
log_info("Single-cell run finished: ", overall, " -> ", run_dir)
quit(save = "no", status = if (overall == "failed") 1 else 0)
