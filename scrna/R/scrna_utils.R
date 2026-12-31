# =============================================================================
# scrna/R/scrna_utils.R  --  helpers for the single-cell RNA-seq module
# =============================================================================
# Source after R/utils.R.
# =============================================================================

SCRNA_ROOT <- file.path(REPO_ROOT, "scrna")

SCRNA_STEPS <- list(
  list(name = "SC01_validate_scrna",      critical = TRUE),
  list(name = "SC02_cell_qc",             critical = TRUE),
  list(name = "SC03_doublets",            critical = TRUE),
  list(name = "SC04_normalise_integrate", critical = TRUE),
  list(name = "SC05_clusters",            critical = TRUE),
  list(name = "SC06_markers",             critical = FALSE),
  list(name = "SC07_cell_types",          critical = TRUE),
  list(name = "SC08_composition",         critical = FALSE),
  list(name = "SC09_pseudobulk_de",       critical = FALSE),
  list(name = "SC10_scrna_report",        critical = FALSE),
  list(name = "SC11_velocity",            critical = FALSE),
  list(name = "SC12_communication",       critical = FALSE),
  list(name = "SC13_splicing",            critical = FALSE),
  list(name = "SC14_polya_sites",         critical = FALSE),
  list(name = "SC15_integration",         critical = FALSE)
)
# Runs before SC01 when the run starts from FASTQ files (fastq_dir): not numbered, so --steps keeps its meaning.
SCRNA_READS_STEP <- list(name = "SC00_reads", critical = TRUE)

SCRNA_LIST_PARAMS <- c("exclude_samples", "covariates", "extra_layers")

# celldex references, as stored on Bioconductor's ExperimentHub (celldex 1.0.0 files). They are read with
# ExperimentHub directly: the celldex package itself is not needed.
CELLDEX_REFS <- list(
  hpca             = list(path = "hpca",             title = "Human Primary Cell Atlas", organism = "human"),
  blueprint_encode = list(path = "blueprint_encode", title = "Blueprint/ENCODE",         organism = "human"),
  monaco_immune    = list(path = "monaco_immune",    title = "Monaco immune cells",      organism = "human"),
  dice             = list(path = "dice",             title = "DICE",                     organism = "human"),
  immgen           = list(path = "immgen",           title = "ImmGen",                   organism = "mouse"),
  mouse_rnaseq     = list(path = "mouse.rnaseq",     title = "Mouse bulk RNA-seq",       organism = "mouse")
)

load_scrna_defaults <- function() yaml::read_yaml(file.path(SCRNA_ROOT, "config", "default_params.yaml"))

load_scrna_params <- function(run_dir, use_resolved = TRUE) {
  params <- load_scrna_defaults()
  p <- file.path(run_dir, "params.yaml")
  if (file.exists(p)) params <- modifyList(params, yaml::read_yaml(p) %||% list())
  r <- file.path(run_dir, "SC01_validate_scrna", "resolved_params.yaml")
  if (use_resolved) {
    if (!file.exists(r)) fail("This step needs step SC01 (input check) to have passed first.")
    params <- modifyList(params, yaml::read_yaml(r) %||% list())
  }
  for (k in SCRNA_LIST_PARAMS) if (k %in% names(params)) params[[k]] <- as_list_param(params[[k]])
  params$run_dir <- normalizePath(run_dir)
  params
}

step_args <- function() {
  suppressPackageStartupMessages(library(optparse))
  parse_args(OptionParser(option_list = list(make_option("--run_dir", type = "character"))))
}

# ---- The Seurat object between steps ------------------------------------------------------------
# Each step that changes the cells or adds results saves <step folder>/sc.rds; the next step reads the latest one.
save_sc <- function(obj, run_dir, step) {
  path <- file.path(run_dir, step, "sc.rds")
  saveRDS(obj, path, compress = FALSE)
  log_info("Saved the Seurat object: ", file.path(step, "sc.rds"), sprintf(" (%d cells x %d genes)", ncol(obj), nrow(obj)))
  invisible(path)
}

load_sc <- function(run_dir, before_step) {
  names <- vapply(SCRNA_STEPS, `[[`, "", "name")
  i <- match(before_step, names)
  for (s in rev(names[seq_len(i - 1)])) {
    p <- file.path(run_dir, s, "sc.rds")
    if (file.exists(p)) {
      log_info("Reading the Seurat object from ", s)
      return(readRDS(p))
    }
  }
  fail("No Seurat object from an earlier step in ", run_dir, ". Run the steps before ", before_step, " first.")
}

# ---- Reading 10x output ---------------------------------------------------------------------------
# A sample entry in input_dir: a folder with the three matrix files (directly, or in filtered_feature_bc_matrix/ or
# outs/filtered_feature_bc_matrix/), a folder with filtered_feature_bc_matrix.h5, or a file <sample>.h5.
find_10x <- function(entry) {
  if (file.exists(entry) && !dir.exists(entry) && grepl("\\.h5$", entry)) return(list(type = "h5", path = entry))
  if (!dir.exists(entry)) return(NULL)
  for (d in c(entry, file.path(entry, "filtered_feature_bc_matrix"), file.path(entry, "outs", "filtered_feature_bc_matrix"))) {
    if (dir.exists(d) && any(file.exists(file.path(d, c("matrix.mtx", "matrix.mtx.gz"))))) return(list(type = "mtx", path = d))
  }
  for (h in c(file.path(entry, "filtered_feature_bc_matrix.h5"), file.path(entry, "outs", "filtered_feature_bc_matrix.h5"))) {
    if (file.exists(h)) return(list(type = "h5", path = h))
  }
  h5 <- list.files(entry, pattern = "\\.h5$", full.names = TRUE)
  if (length(h5) == 1) return(list(type = "h5", path = h5))
  NULL
}

# Gene expression counts of one sample: list(counts = dgCMatrix genes x cells, ids = gene ID per row name).
# Row names are gene symbols (made unique, as Seurat does); the Ensembl IDs are kept for the outputs.
read_10x <- function(src) {
  suppressPackageStartupMessages(library(Seurat))
  if (src$type == "h5") {
    m <- Seurat::Read10X_h5(src$path, use.names = TRUE)
    if (is.list(m)) m <- m[["Gene Expression"]] %||% m[[1]]
    return(list(counts = m, ids = setNames(rep(NA_character_, nrow(m)), rownames(m))))
  }
  # the three files, gzipped or not, Cell Ranger v3 (features.tsv) or v2 (genes.tsv) names
  pick <- function(names) { f <- file.path(src$path, names); f <- f[file.exists(f)]; if (length(f)) f[1] else NA_character_ }
  mtx <- pick(c("matrix.mtx.gz", "matrix.mtx"))
  feat <- pick(c("features.tsv.gz", "features.tsv", "genes.tsv.gz", "genes.tsv"))
  bc <- pick(c("barcodes.tsv.gz", "barcodes.tsv"))
  if (anyNA(c(mtx, feat, bc))) stop("expected matrix.mtx, features.tsv (or genes.tsv) and barcodes.tsv (gzipped or not) in ", src$path)
  m <- as(Matrix::readMM(gzfile(mtx)), "CsparseMatrix")             # gzfile() reads plain files too
  f <- utils::read.delim(feat, header = FALSE, stringsAsFactors = FALSE, quote = "")
  barcodes <- readLines(gzfile(bc))
  if (nrow(f) != nrow(m) || length(barcodes) != ncol(m))
    stop(sprintf("the files do not match: %d x %d matrix, %d genes, %d barcodes", nrow(m), ncol(m), nrow(f), length(barcodes)))
  if (ncol(f) >= 3) { ge <- f[[3]] %in% c("Gene Expression", "") | is.na(f[[3]]); m <- m[ge, , drop = FALSE]; f <- f[ge, , drop = FALSE] }
  sym <- if (ncol(f) >= 2) as.character(f[[2]]) else as.character(f[[1]])
  rownames(m) <- make.unique(sym); colnames(m) <- barcodes
  m <- as(m, "dgCMatrix")
  ids <- setNames(as.character(f[[1]]), rownames(m))
  list(counts = m, ids = ids)
}

# ---- celldex references through ExperimentHub ----------------------------------------------------
experimenthub_cache <- function() {
  if (nzchar(Sys.getenv("EXPERIMENT_HUB_CACHE"))) return(Sys.getenv("EXPERIMENT_HUB_CACHE"))
  home <- Sys.getenv("COPILOT_HOME")
  if (nzchar(home)) { d <- file.path(home, "cache", "experimenthub"); dir.create(d, recursive = TRUE, showWarnings = FALSE); return(d) }
  ""
}

load_celldex <- function(name) {
  ref <- CELLDEX_REFS[[name]]
  if (is.null(ref)) fail("Unknown annotation_reference '", name, "'. Use one of: ", paste(names(CELLDEX_REFS), collapse = ", "), ", file, none.")
  suppressPackageStartupMessages({ library(ExperimentHub); library(SummarizedExperiment) })
  cache <- experimenthub_cache()
  if (nzchar(cache)) setExperimentHubOption("CACHE", cache)
  eh <- tryCatch(ExperimentHub(ask = FALSE), error = function(e) fail("Could not reach Bioconductor's ExperimentHub to download the ",
    ref$title, " reference (", conditionMessage(e), "). On a server without internet, set annotation_reference: file."))
  q <- query(eh, c("celldex", paste0(ref$path, "/1.0.0/")))
  pick <- function(f) { i <- which(endsWith(q$rdatapath, paste0(ref$path, "/1.0.0/", f))); if (!length(i)) fail("ExperimentHub has no ", ref$path, "/", f); names(q)[i[1]] }
  lc <- eh[[pick("logcounts.rds")]]
  cd <- eh[[pick("coldata.rds")]]
  SummarizedExperiment(list(logcounts = lc), colData = cd)
}

# ---- Sparse helpers ----------------------------------------------------------------------------
# Sum the columns (cells) of a sparse matrix by group: genes x groups.
sum_by_group <- function(m, groups) {
  g <- factor(groups)
  ind <- Matrix::sparseMatrix(i = seq_along(g), j = as.integer(g), x = 1, dims = c(length(g), nlevels(g)),
                              dimnames = list(NULL, levels(g)))
  m %*% ind
}

safe_file_name <- function(x) gsub("[^A-Za-z0-9._-]+", "_", x)

# ---- Figures ------------------------------------------------------------------------------------
many_colours <- function(n) {
  base <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#999999", "#882255", "#44AA99",
            "#117733", "#332288", "#AA4499", "#88CCEE", "#DDCC77", "#661100", "#6699CC", "#AA4466", "#4477AA", "#228833")
  if (n <= length(base)) base[seq_len(n)] else grDevices::hcl.colors(n, "Dynamic")
}

umap_point_size <- function(n, params) {
  if (!is.null(params$point_size)) return(as.numeric(params$point_size))
  if (n > 50000) 0.1 else if (n > 10000) 0.25 else if (n > 2000) 0.5 else 1
}

# ---- Tools outside R ------------------------------------------------------------------------------
# A program: the path given, else next to this R (the scrna environment holds STAR and samtools), else the PATH.
find_tool <- function(name, given = NULL) {
  if (!is.null(given) && nzchar(given) && file.exists(given)) return(normalizePath(given))
  here <- file.path(R.home(), "..", "..", "bin", name)      # <env>/lib/R -> <env>/bin
  if (file.exists(here)) return(normalizePath(here))
  p <- Sys.which(name)
  if (nzchar(p)) unname(p) else NULL
}

# The Python of the single-cell Python environment (scVelo, LIANA, mofapy2): scrna_python, $SCRNA_PYTHON,
# $COPILOT_HOME/envs/scpy (scrna/install/install_scrna.sh makes it). NULL when there is none.
scrna_python <- function(params) {
  home <- Sys.getenv("COPILOT_HOME")
  for (p in c(params$scrna_python, Sys.getenv("SCRNA_PYTHON"), if (nzchar(home)) file.path(home, "envs", "scpy", "bin", "python"))) {
    if (!is.null(p) && nzchar(p) && file.exists(p)) return(normalizePath(p))
  }
  NULL
}

digest_of <- function(x) {
  f <- tempfile(); on.exit(unlink(f)); writeLines(as.character(x), f); unname(tools::md5sum(f))
}

# Run a script of scrna/py/ with the scrna Python; stops the step with the script's last lines if it fails.
run_python_script <- function(python, script, args, log_file) {
  code <- system2(python, c(shQuote(file.path(SCRNA_ROOT, "py", script)), args), stdout = log_file, stderr = log_file,
                  env = c("MPLBACKEND=Agg", "PYTHONNOUSERSITE=1", "NUMBA_CACHE_DIR=/tmp/numba_cache"))
  lines <- if (file.exists(log_file)) readLines(log_file, warn = FALSE) else character(0)
  cat(paste0("    py| ", tail(lines, 40), "\n"), sep = "")
  if (code != 0) fail(script, " failed (exit ", code, "):\n", paste(tail(lines, 12), collapse = "\n"))
  invisible(lines)
}

# Cells of the final object as a table for the Python steps: cell, sample, barcode, group, cell type, UMAP, embedding.
export_cells_table <- function(obj, params, path) {
  md <- obj[[]]
  um <- Seurat::Embeddings(obj, "umap")
  red <- if ("harmony" %in% Seurat::Reductions(obj)) "harmony" else "pca"
  emb <- Seurat::Embeddings(obj, red)[, seq_len(min(30, ncol(Seurat::Embeddings(obj, red)))), drop = FALSE]
  colnames(emb) <- sprintf("emb_%d", seq_len(ncol(emb)))
  bc <- substring(colnames(obj), nchar(as.character(md$sample)) + 2)
  df <- data.frame(cell = colnames(obj), sample = md$sample, barcode = sub("-1$", "", bc), group = md[[params$condition]],
                   cell_type = md$cell_type, umap_1 = um[, 1], umap_2 = um[, 2], emb, check.names = FALSE, stringsAsFactors = FALSE)
  for (cv in params$covariates) if (cv %in% names(md)) df[[cv]] <- md[[cv]]
  data.table::fwrite(df, path)
  invisible(df)
}
