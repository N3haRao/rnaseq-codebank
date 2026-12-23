#!/usr/bin/env Rscript
# =============================================================================
# run_rare.R  --  rare-disease RNA analysis (Tier 1), one run
# =============================================================================
# Built like the other modules' entry points:
#   1. creates a run folder  runs/<YYYYmmdd-HHMMSS>_<run_name>/
#   2. merges parameters (rare defaults < --config < --based_on run < flags) and saves params.yaml
#   3. copies the sample sheet, counts and junction count tables into inputs/ (BAM and VCF files are
#      large: they are read where they are, and their checksums of the first MB are recorded)
#   4. runs R01-R07, each in its own R process with its own log
#   5. writes provenance.json and run_summary.json
#
# Usage
#   Rscript rare/scripts/run_rare.R --sample_sheet samples.tsv --counts_file counts.csv --gtf_file genes.gtf
#   Rscript rare/scripts/run_rare.R --config my_rare.yaml
#   Rscript rare/scripts/run_rare.R --based_on runs/<run> --set "outrider_padj=0.01"
# Exit code: 0 = critical steps passed, 1 = a critical step failed.
# =============================================================================

REPO_ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "rare/scripts/x"), "..", ".."))
})
source(file.path(REPO_ROOT, "R", "utils.R"))
source(file.path(REPO_ROOT, "rare", "R", "rare_utils.R"))
suppressPackageStartupMessages(library(optparse))

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character", help = "Run config YAML (values that differ from rare/config/default_params.yaml)"),
  make_option("--based_on", type = "character", help = "Start from the parameters of an earlier rare-disease run folder"),
  make_option("--runs_dir", type = "character", help = "Where run folders are created (default: <repo>/runs)"),
  make_option("--run_name", type = "character", help = "Short label for the run folder name"),
  make_option("--steps", type = "character", default = "1-7", help = "Steps to run, e.g. 1-7 or 1,3,6,7 [default %default]"),
  make_option("--set", type = "character", help = "Overrides, e.g. \"outrider_padj=0.01;candidate_genes=[TIMMDC1, CLPP]\""),
  make_option("--sample_sheet", type = "character", help = "Sample sheet (sample_id, role, ...)"),
  make_option("--counts_file", type = "character", help = "Gene counts table (genes x samples)"),
  make_option("--gtf_file", type = "character", help = "GTF annotation of the same genome")
), description = "Rare-disease RNA analysis: expression, splicing and allelic outliers per patient."))

steps <- local({
  s <- gsub(" ", "", opt$steps)
  n <- unlist(lapply(strsplit(s, ",")[[1]], function(p) if (grepl("-", p)) { r <- as.integer(strsplit(p, "-")[[1]]); seq(r[1], r[2]) } else as.integer(p)))
  n <- sort(unique(n))
  if (any(is.na(n)) || any(n < 1 | n > length(RARE_STEPS))) stop("--steps must use numbers 1 to ", length(RARE_STEPS))
  n
})

# ---- Parameters -------------------------------------------------------------------
defaults <- load_rare_defaults()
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
  cfg_vals <- yaml::read_yaml(cfg) %||% list()
  # relative paths in a config are relative to the config file
  for (k in c("sample_sheet", "counts_file", "gtf_file", "junction_counts_file", "site_counts_file", "candidate_genes_file")) {
    v <- cfg_vals[[k]]
    if (!is_blank(v) && !grepl("^/", v) && file.exists(file.path(dirname(cfg), v))) cfg_vals[[k]] <- normalizePath(file.path(dirname(cfg), v))
  }
  params <- modifyList(params, cfg_vals)
}
cli <- opt[intersect(c("sample_sheet", "counts_file", "gtf_file", "run_name"), names(opt))]
params <- modifyList(params, c(cli[!vapply(cli, is.null, logical(1))], parse_set_string(opt$set)))
for (k in RARE_LIST_PARAMS) if (k %in% names(params)) params[[k]] <- as_list_param(params[[k]])
unknown <- setdiff(names(params), c(names(defaults), "based_on", "original_inputs"))
if (length(unknown)) log_warn("Unknown parameter(s) ignored (typo?): ", paste(unknown, collapse = ", "))

# ---- Run folder with copies of the small inputs -----------------------------------------
runs_dir <- opt$runs_dir %||% file.path(REPO_ROOT, "runs")
dir.create(runs_dir, showWarnings = FALSE, recursive = TRUE)
run_dir <- file.path(normalizePath(runs_dir), paste0(format(Sys.time(), "%Y%m%d-%H%M%S"), "_", make.names(params$run_name %||% "rare")))
while (dir.exists(run_dir)) { Sys.sleep(1); run_dir <- paste0(run_dir, "b") }
dir.create(file.path(run_dir, "inputs"), recursive = TRUE)
dir.create(file.path(run_dir, "logs"))
orig <- list()
for (k in c("sample_sheet", "counts_file", "junction_counts_file", "site_counts_file", "candidate_genes_file")) {
  src <- resolve_path(params[[k]])
  if (!is.null(src) && file.exists(src) && !dir.exists(src)) {
    dest <- file.path(run_dir, "inputs", basename(src))
    file.copy(src, dest)
    orig[[k]] <- src
    params[[k]] <- normalizePath(dest)
  }
}
if (!is.null(params$gtf_file)) params$gtf_file <- resolve_path(params$gtf_file)
params$original_inputs <- params$original_inputs %||% orig
write_yaml_file(params, file.path(run_dir, "params.yaml"),
                header = c("Parameters requested for this rare-disease run (defaults + config + overrides).",
                           "Step R01 fills in what it found: see R01_validate_inputs/resolved_params.yaml"))
log_info("New rare-disease run: ", run_dir)

# ---- Steps --------------------------------------------------------------------------
rscript <- file.path(R.home("bin"), "Rscript")
records <- list()
overall <- "success"
for (i in steps) {
  st <- RARE_STEPS[[i]]
  log_file <- file.path(run_dir, "logs", paste0(st$name, ".log"))
  log_info(sprintf("Step %d/%d: %s ...", i, length(RARE_STEPS), st$name))
  t0 <- Sys.time()
  code <- system(paste(shQuote(rscript), shQuote(rare_step_script(st$name)), "--run_dir", shQuote(run_dir),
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
all_pkgs <- list()
for (s in names(records)) {
  p <- read_json_file(file.path(run_dir, "provenance", paste0(s, ".json")))
  if (!is.null(p$packages)) all_pkgs <- modifyList(all_pkgs, as.list(p$packages))
}
resolved_path <- file.path(run_dir, "R01_validate_inputs", "resolved_params.yaml")
write_json_file(list(
  run_id = basename(run_dir), module = "rare", status = overall, finished = timestamp_now(),
  code_bank = list(version = CODE_BANK_VERSION, module = "rare",
                   commit = if (length(commit) && is.null(attr(commit, "status"))) commit[1] else NULL),
  r_version = R.version.string, platform = R.version$platform, packages = all_pkgs,
  parameters_requested = yaml::read_yaml(file.path(run_dir, "params.yaml")),
  parameters_resolved = if (file.exists(resolved_path)) yaml::read_yaml(resolved_path) else NULL,
  input_md5 = md5_of(list.files(file.path(run_dir, "inputs"), full.names = TRUE)),
  steps = records,
  rerun_command = sprintf("Rscript rare/scripts/run_rare.R --based_on runs/%s", basename(run_dir))
), file.path(run_dir, "provenance.json"))

val <- read_json_file(file.path(run_dir, "R01_validate_inputs", "validation_report.json"))
cand <- read_json_file(file.path(run_dir, "R06_candidates", "candidates_summary.json"))
warn <- if (!is.null(val) && length(val$checks)) {
  ch <- val$checks
  ch <- ch[ch$status %in% c("warning", "fail"), , drop = FALSE]
  if (NROW(ch)) as.list(paste0("[validation:", ch$id, "] ", ch$message)) else list()
} else list()
write_json_file(list(
  run_id = basename(run_dir), module = "rare", status = overall,
  steps = lapply(records, `[[`, "status"),
  cohort = cand$cohort, probands = cand$probands, analyses = cand$analyses,
  warnings = warn
), file.path(run_dir, "run_summary.json"))
log_info("Rare-disease run finished: ", overall, " -> ", run_dir)
quit(save = "no", status = if (overall == "failed") 1 else 0)
