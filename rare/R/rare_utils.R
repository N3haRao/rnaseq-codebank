# =============================================================================
# rare/R/rare_utils.R  --  helpers for the rare-disease module
# =============================================================================
# Source after R/utils.R (and R/gtf.R when gene coordinates are needed).
# =============================================================================

RARE_ROOT <- file.path(REPO_ROOT, "rare")

RARE_STEPS <- list(
  list(name = "R01_validate_inputs",    critical = TRUE),
  list(name = "R02_qc_identity",        critical = FALSE),
  list(name = "R03_expression_outliers", critical = FALSE),
  list(name = "R04_splicing_outliers",  critical = FALSE),
  list(name = "R05_monoallelic",        critical = FALSE),
  list(name = "R06_candidates",         critical = TRUE),
  list(name = "R07_report",             critical = FALSE)
)

ROLES <- c("proband", "affected", "parent", "sibling", "control")
RARE_LIST_PARAMS <- c("candidate_genes", "af_info_keys")

load_rare_defaults <- function() yaml::read_yaml(file.path(RARE_ROOT, "config", "default_params.yaml"))

rare_step_script <- function(name) file.path(RARE_ROOT, "scripts", paste0(name, ".R"))

# Parameters of a run: defaults < <run_dir>/params.yaml < what R01 resolved
load_rare_params <- function(run_dir, use_resolved = TRUE) {
  params <- load_rare_defaults()
  p <- file.path(run_dir, "params.yaml")
  if (file.exists(p)) params <- modifyList(params, yaml::read_yaml(p) %||% list())
  r <- file.path(run_dir, "R01_validate_inputs", "resolved_params.yaml")
  if (use_resolved) {
    if (!file.exists(r)) fail("This step needs step R01 (input check) to have passed first.")
    params <- modifyList(params, yaml::read_yaml(r) %||% list())
  }
  for (k in RARE_LIST_PARAMS) if (k %in% names(params)) params[[k]] <- as_list_param(params[[k]])
  params$run_dir <- normalizePath(run_dir)
  params
}

# Command line of every step script: --run_dir only
rare_step_start <- function(step, desc) {
  suppressPackageStartupMessages(library(optparse))
  opt <- parse_args(OptionParser(option_list = list(make_option("--run_dir", type = "character")), description = desc))
  if (is_blank(opt$run_dir)) fail("--run_dir is required.")
  params <- load_rare_params(opt$run_dir, use_resolved = step != "R01_validate_inputs")
  list(params = params, run_dir = params$run_dir, out = step_dir(params$run_dir, step), started = Sys.time())
}

# The validated sample sheet and counts written by R01
read_rare_samples <- function(run_dir) {
  d <- read_table_file(file.path(run_dir, "R01_validate_inputs", "samples_validated.csv"))
  d$sample_id <- as.character(d$sample_id)
  for (k in c("family_id", "sex", "batch", "bam", "allele_counts", "vcf", "hpo_terms")) if (k %in% names(d)) {
    v <- as.character(d[[k]]); v[!is.na(v) & trimws(v) == ""] <- NA; d[[k]] <- v
  }
  d
}
read_rare_counts <- function(run_dir) {
  p <- file.path(run_dir, "R01_validate_inputs", "counts_validated.csv.gz")
  if (!file.exists(p)) return(NULL)
  d <- read_table_file(p)
  m <- as.matrix(d[, -1, drop = FALSE])
  rownames(m) <- d[[1]]
  storage.mode(m) <- "integer"
  m
}

# Gene table from a GTF: gene_id, gene_name, chr, start, end, strand, exonic length (union of exons)
gene_table_from_gtf <- function(path) {
  ex <- read_gtf(path, features = "exon")
  ex <- ex[!is.na(ex$gene_id), ]
  ex$gene_id_nov <- sub("\\.[0-9]+$", "", ex$gene_id)
  dt <- data.table::as.data.table(ex)
  data.table::setorder(dt, gene_id, start)
  # union of exon intervals per gene
  len <- dt[, {
    s <- start; e <- end; tot <- 0; cs <- s[1]; ce <- e[1]
    if (length(s) > 1) for (i in 2:length(s)) {
      if (s[i] <= ce + 1) { ce <- max(ce, e[i]) } else { tot <- tot + ce - cs + 1; cs <- s[i]; ce <- e[i] }
    }
    list(length = tot + ce - cs + 1)
  }, by = gene_id]
  pos <- dt[, .(gene_name = gene_name[1], chr = chr[1], start = min(start), end = max(end), strand = strand[1]), by = gene_id]
  out <- merge(pos, len, by = "gene_id")
  out$gene_name[is.na(out$gene_name) | out$gene_name == ""] <- out$gene_id[is.na(out$gene_name) | out$gene_name == ""]
  as.data.frame(out)
}

# Match gene identifiers of a counts table to the gene table (by ID with or without version, else by name)
match_genes <- function(ids, genes) {
  if (is.null(genes)) return(rep(NA_integer_, length(ids)))
  k <- match(sub("\\.[0-9]+$", "", ids), sub("\\.[0-9]+$", "", genes$gene_id))
  miss <- is.na(k)
  k[miss] <- match(ids[miss], genes$gene_name)
  k
}

gene_label <- function(ids, genes) {
  k <- match_genes(ids, genes)
  ifelse(is.na(k), ids, genes$gene_name[k])
}

# Read a check list into validation_report.json / .md (same layout as the other modules)
make_checker <- function(out_dir, title) {
  env <- new.env()
  env$checks <- list()
  env$check <- function(id, status, message) {
    env$checks[[length(env$checks) + 1]] <- list(id = id, status = status, message = message)
    (if (status == "pass") log_info else log_warn)(sprintf("[%s] %s: %s", status, id, message))
  }
  env$finish <- function() {
    st <- vapply(env$checks, `[[`, "", "status")
    overall <- if (any(st == "fail")) "fail" else if (any(st == "warning")) "warning" else "pass"
    write_json_file(list(status = overall, n_fail = sum(st == "fail"), n_warning = sum(st == "warning"), checks = env$checks),
                    file.path(out_dir, "validation_report.json"))
    writeLines(c(paste0("# ", title), "", sprintf("Overall: **%s**", overall), "",
                 vapply(env$checks, function(c) sprintf("- **%s** (%s): %s", c$id, c$status, c$message), "")),
               file.path(out_dir, "validation_report.md"))
    overall
  }
  env
}

probands_of <- function(samples) samples$sample_id[samples$role %in% c("proband", "affected")]

# ---- Variants and allele counts ------------------------------------------------------------
# A VCF (plain or .gz) as a data.frame: chr, pos, ref, alt, filter, info, gt (of `sample`, else the first sample).
# Light reader (no Bioconductor): enough for SNV/indel positions, genotypes and INFO allele frequencies.
read_vcf_simple <- function(path, sample = NULL) {
  con <- if (grepl("\\.gz$|\\.bgz$", path)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con))
  lines <- readLines(con, warn = FALSE)
  hdr <- lines[startsWith(lines, "#CHROM")]
  body <- lines[!startsWith(lines, "#")]
  cols <- if (length(hdr)) strsplit(sub("^#", "", hdr[1]), "\t")[[1]] else c("CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO")
  if (!length(body)) return(data.frame(chr = character(0), pos = integer(0), ref = character(0), alt = character(0),
                                       filter = character(0), info = character(0), gt = character(0)))
  f <- data.table::tstrsplit(body, "\t", fixed = TRUE)
  sc <- if (length(cols) > 9) { k <- if (!is.null(sample) && sample %in% cols) match(sample, cols) else 10; k } else NA
  gt <- rep(NA_character_, length(body))
  if (!is.na(sc) && length(f) >= sc) {
    fmt <- f[[9]]
    pos_gt <- vapply(strsplit(fmt, ":", fixed = TRUE), function(z) match("GT", z), 1L)
    vals <- strsplit(f[[sc]], ":", fixed = TRUE)
    gt <- vapply(seq_along(vals), function(i) if (is.na(pos_gt[i])) NA_character_ else vals[[i]][pos_gt[i]], "")
  }
  data.frame(chr = f[[1]], pos = as.integer(f[[2]]), ref = f[[4]], alt = f[[5]], filter = f[[7]], info = f[[8]],
             gt = gt, stringsAsFactors = FALSE)
}

is_het <- function(gt) !is.na(gt) & grepl("^(0[/|]1|1[/|]0)$", gt)

info_value <- function(info, key) {
  m <- regexpr(paste0("(^|;)", key, "=[^;]*"), info)
  out <- rep(NA_character_, length(info))
  out[m > 0] <- sub(paste0("^;?", key, "="), "", regmatches(info, m))
  out
}

# Population allele frequency from the first INFO key present (comma lists: the largest)
population_af <- function(info, keys) {
  af <- rep(NA_real_, length(info))
  for (k in keys) {
    v <- info_value(info, k)
    num <- suppressWarnings(vapply(strsplit(ifelse(is.na(v), "", v), ","), function(z) if (length(z)) max(as.numeric(z), na.rm = TRUE) else NA_real_, 1))
    num[!is.finite(num)] <- NA
    af[is.na(af)] <- num[is.na(af)]
  }
  af
}

# Allele counts per heterozygous SNV (GATK ASEReadCounter table, or any table with these columns)
read_allele_counts <- function(path) {
  d <- read_table_file(path)
  names(d) <- tolower(names(d))
  alias <- c(contig = "chr", chrom = "chr", chromosome = "chr", position = "pos", refallele = "ref", altallele = "alt",
             refcount = "ref_count", altcount = "alt_count", totalcount = "total_count")
  for (a in names(alias)) if (a %in% names(d)) names(d)[names(d) == a] <- alias[[a]]
  need <- c("chr", "pos", "ref_count", "alt_count")
  if (!all(need %in% names(d))) fail("Allele count file ", basename(path), " needs the columns contig, position, refCount, altCount (GATK ASEReadCounter).")
  if (!"total_count" %in% names(d)) d$total_count <- d$ref_count + d$alt_count
  d$pos <- as.integer(d$pos)
  d
}
