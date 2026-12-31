#!/usr/bin/env Rscript
# =============================================================================
# SC00_reads.R  --  raw reads (FASTQ) to count matrices with STARsolo
# =============================================================================
# Runs only when the run starts from FASTQ files (fastq_dir) instead of count matrices. For each sample:
#   STARsolo (STAR's single-cell mode, open source) maps the reads, corrects cell barcodes against the 10x
#   whitelist, collapses UMIs and calls cells (EmptyDrops, as Cell Ranger 3+), and counts at once:
#     Gene       exonic reads per gene and cell        -> the counts SC01 reads (cells)
#     GeneFull   exonic + intronic reads per gene        -> the counts SC01 reads (nuclei: assay = nuclei)
#     Velocyto   spliced / unspliced / ambiguous counts  -> RNA velocity (SC11)
#     SJ         reads per splice junction and cell       -> splicing per cell type (SC13)
#   and (keep_bam) a coordinate-sorted BAM with cell (CB), UMI (UB) and gene (GX) tags -> poly(A) sites (SC14).
# Settings follow Cell Ranger 4+ (Kaminow et al. 2021: STARsolo then matches Cell Ranger's counts):
#   --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts --soloUMIfiltering MultiGeneUMI_CR --soloUMIdedup 1MM_CR
#   --clipAdapterType CellRanger4 --outFilterScoreMin 30 --soloCellFilter EmptyDrops_CR
#
# Inputs (fastq_dir): Cell Ranger / bcl2fastq names, <sample>_S1_L001_R1_001.fastq.gz and _R2_ (several lanes are
# joined), or one folder per sample holding them. R1 = cell barcode + UMI, R2 = cDNA. Chemistry: auto (from the R1
# length: 26 nt = 10x v2, 28 nt or more = 10x v3/v3.1) or chemistry: 10x_v2 | 10x_v3. Whitelist: auto (10x's list
# for that chemistry, downloaded once into the cache from the kallisto | bustools project's copy on GitHub; the number of
# barcodes is checked), a file (Cell Ranger's lib/python/cellranger/barcodes/), or none.
# Reference: star_index (a STAR index folder), or genome_fasta + gtf: the index is built once into the cache.
#
# Outputs (in <run_dir>/SC00_reads/): <sample>/ (STARsolo output: Solo.out/..., Log.final.out, BAM),
# counts/<sample> -> the filtered count matrix of each sample (what SC01 reads), reads_per_sample.csv,
# reads_summary.json
# =============================================================================

REPO_ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "scrna/scripts/x"), "..", ".."))
})
source(file.path(REPO_ROOT, "R", "utils.R"))
source(file.path(REPO_ROOT, "scrna", "R", "scrna_utils.R"))

STEP <- "SC00_reads"
started <- Sys.time()
params <- load_scrna_params(step_args()$run_dir, use_resolved = FALSE)
run_dir <- params$run_dir
out_dir <- step_dir(run_dir, STEP)
star <- find_tool("STAR", params$star_path)
if (is.null(star)) fail("STAR not found (needed to process raw reads). Install it with scrna/install/install_scrna.sh, ",
                        "or start from Cell Ranger / STARsolo count matrices (input_dir).")
star_version <- tryCatch(system2(star, "--version", stdout = TRUE)[1], error = function(e) "unknown")
log_info("Step SC00: reads to counts with STARsolo (STAR ", star_version, ")")

# ---- samples and their FASTQ files ----------------------------------------------------------------------
fq_dir <- params$fastq_dir
if (is.null(fq_dir) || !dir.exists(fq_dir)) fail("fastq_dir not found: ", fq_dir %||% "(not set)")
fq <- list.files(fq_dir, pattern = "\\.f(ast)?q(\\.gz)?$", recursive = TRUE, full.names = TRUE)
if (!length(fq)) fail("No FASTQ files (.fastq.gz / .fq.gz) in ", fq_dir)
read_of <- function(f) {
  b <- basename(f)
  m <- regmatches(b, regexec("^(.*?)(?:_S[0-9]+)?(?:_L[0-9]{3})?_(R[12]|I[12])(?:_[0-9]{3})?\\.f(?:ast)?q(?:\\.gz)?$", b))[[1]]
  if (!length(m)) return(c(NA, NA))
  sample <- m[2]
  # a per-sample folder wins over the file name prefix (Cell Ranger layout: <sample>/<prefix>_S1_L001_R1_001.fastq.gz)
  parent <- basename(dirname(f))
  if (normalizePath(dirname(f)) != normalizePath(fq_dir) && !identical(parent, sample)) sample <- parent
  c(sample, m[3])
}
info <- t(vapply(fq, read_of, character(2)))
tab <- data.frame(file = fq, sample = info[, 1], read = info[, 2], stringsAsFactors = FALSE)
bad <- tab$file[is.na(tab$sample)]
if (length(bad)) log_warn("FASTQ files not named <sample>_..._R1/R2_....fastq.gz were ignored: ", paste(basename(head(bad, 5)), collapse = ", "))
tab <- tab[!is.na(tab$sample) & tab$read %in% c("R1", "R2"), ]
samples <- sort(unique(tab$sample))
if (length(params$exclude_samples)) samples <- setdiff(samples, params$exclude_samples)
for (s in samples) {
  r1 <- sort(tab$file[tab$sample == s & tab$read == "R1"]); r2 <- sort(tab$file[tab$sample == s & tab$read == "R2"])
  if (length(r1) != length(r2) || !length(r1)) fail("Sample ", s, ": ", length(r1), " R1 and ", length(r2), " R2 files (need pairs).")
}
log_info(sprintf("%d samples from %d FASTQ files: %s", length(samples), nrow(tab), paste(samples, collapse = ", ")))
if (!is.null(params$metadata_file) && file.exists(params$metadata_file)) {
  meta_ids <- as.character(utils::read.csv(params$metadata_file, check.names = FALSE)[[1]])
  miss <- setdiff(samples, meta_ids)
  if (length(miss)) fail("FASTQ samples not in the sample table (first column): ", paste(miss, collapse = ", "))
}

# ---- chemistry and whitelist --------------------------------------------------------------------------
r1_len <- local({
  con <- gzfile(tab$file[tab$sample == samples[1] & tab$read == "R1"][1]); on.exit(close(con))
  l <- readLines(con, n = 4000)
  stats::median(nchar(l[seq(2, length(l), 4)]))
})
chem <- params$chemistry %||% "auto"
if (identical(chem, "auto")) chem <- if (r1_len >= 28) "10x_v3" else if (r1_len >= 26) "10x_v2" else
  fail(sprintf("R1 reads are %d nt: too short for a 10x barcode + UMI (26 or 28 nt). Set chemistry, or check that R1 is the barcode read.", r1_len))
umi_len <- switch(chem, "10x_v2" = 10, "10x_v3" = 12, fail("chemistry must be auto, 10x_v2 or 10x_v3 (not ", chem, ")"))
log_info(sprintf("Chemistry: %s (R1 %d nt: 16 nt barcode + %d nt UMI)", chem, r1_len, umi_len))

cache_root <- function(sub) {
  home <- Sys.getenv("COPILOT_HOME")
  d <- if (nzchar(params$reads_cache %||% "")) params$reads_cache else if (nzchar(home)) file.path(home, "cache", "scrna_reads") else file.path(out_dir, "cache")
  d <- file.path(d, sub); dir.create(d, recursive = TRUE, showWarnings = FALSE); d
}
wl <- params$barcode_whitelist %||% "auto"
if (identical(wl, "auto")) {
  # 10x's lists (737K-august-2016 for v2, 3M-february-2018 for v3) as the kallisto | bustools project distributes them
  # (10x ships them inside Cell Ranger only); the number of barcodes is checked after the download
  src <- if (chem == "10x_v2")
    list(name = "737K-august-2016.txt", n = 737280L, url = "https://github.com/BUStools/getting_started/releases/download/getting_started/10xv2_whitelist.txt") else
    list(name = "3M-february-2018.txt", n = 6794880L, url = "https://github.com/BUStools/getting_started/releases/download/species_mixing/10xv3_whitelist.txt")
  wl <- file.path(cache_root("whitelists"), src$name)
  if (!file.exists(wl)) {
    log_info("Downloading the 10x barcode whitelist ", src$name, " (once) ...")
    part <- paste0(wl, ".part")
    ok <- tryCatch(utils::download.file(src$url, part, quiet = TRUE, mode = "wb") == 0, error = function(e) FALSE)
    n <- if (ok) length(readLines(part)) else 0L
    if (!ok || n != src$n) {
      unlink(part)
      fail("Could not download the 10x barcode whitelist ", src$name, if (ok) sprintf(" (got %d barcodes, expected %d)", n, src$n), " from ", src$url,
           ". Give the file with barcode_whitelist: it comes with Cell Ranger (lib/python/cellranger/barcodes/", src$name,
           "[.gz]), or set barcode_whitelist: none (no barcode correction).")
    }
    file.rename(part, wl)
  }
}
if (!identical(wl, "none") && grepl("\\.gz$", wl)) {           # STAR reads the list as plain text
  plain <- sub("\\.gz$", "", wl)
  if (!file.exists(plain)) writeLines(readLines(gzfile(wl)), plain)
  wl <- plain
}
if (!identical(wl, "none") && !file.exists(wl)) fail("barcode_whitelist not found: ", wl)

# ---- STAR index ----------------------------------------------------------------------------------------
idx <- params$star_index
if (is.null(idx) || identical(idx, "auto")) {
  fa <- params$genome_fasta; gtf <- params$gtf
  if (is.null(fa) || is.null(gtf) || !file.exists(fa) || !file.exists(gtf))
    fail("Give star_index (a STAR index folder), or genome_fasta and gtf to build one (once; kept in the cache).")
  key <- substr(digest_of(c(normalizePath(fa), file.size(fa), normalizePath(gtf), file.size(gtf), star_version)), 1, 12)
  idx <- file.path(cache_root("star_index"), key)
  if (!file.exists(file.path(idx, "SA"))) {
    glen <- sum(as.numeric(file.size(fa)))
    sa <- min(14, floor(log2(glen) / 2 - 1))
    log_info(sprintf("Building the STAR index (once) in %s (genomeSAindexNbases %d) ...", idx, sa))
    tmp <- paste0(idx, ".part"); unlink(tmp, recursive = TRUE); dir.create(tmp, recursive = TRUE)
    code <- system2(star, c("--runMode", "genomeGenerate", "--runThreadN", params$threads, "--genomeDir", shQuote(tmp),
                            "--genomeFastaFiles", shQuote(fa), "--sjdbGTFfile", shQuote(gtf), "--sjdbOverhang", 100,
                            "--genomeSAindexNbases", sa, "--outFileNamePrefix", shQuote(paste0(tmp, "/"))),
                    stdout = file.path(out_dir, "star_index.log"), stderr = file.path(out_dir, "star_index.log"))
    if (code != 0) fail("STAR could not build the index; see ", file.path(STEP, "star_index.log"))
    unlink(idx, recursive = TRUE); file.rename(tmp, idx)
  }
}
if (!file.exists(file.path(idx, "SA"))) fail("star_index is not a STAR index folder (no SA file): ", idx)

# ---- STARsolo per sample -----------------------------------------------------------------------------
count_feature <- if (identical(params$assay, "nuclei")) "GeneFull" else "Gene"
keep_bam <- params$keep_bam %||% "auto"
keep_bam <- if (identical(keep_bam, "auto")) !identical(params$apa, FALSE) && !identical(params$apa, "no") else isTRUE(keep_bam)
rows <- list()
dir.create(file.path(out_dir, "counts"), showWarnings = FALSE)
for (s in samples) {
  r1 <- sort(tab$file[tab$sample == s & tab$read == "R1"]); r2 <- sort(tab$file[tab$sample == s & tab$read == "R2"])
  sd <- file.path(out_dir, s); dir.create(sd, showWarnings = FALSE)
  args <- c("--runThreadN", params$threads, "--genomeDir", shQuote(idx),
            "--readFilesIn", shQuote(paste(r2, collapse = ",")), shQuote(paste(r1, collapse = ",")),
            if (all(grepl("\\.gz$", c(r1, r2)))) c("--readFilesCommand", "zcat"),
            "--soloType", "CB_UMI_Simple", "--soloCBstart", 1, "--soloCBlen", 16, "--soloUMIstart", 17, "--soloUMIlen", umi_len,
            "--soloBarcodeReadLength", 0,
            "--soloCBwhitelist", if (identical(wl, "none")) "None" else shQuote(wl),
            if (!identical(wl, "none")) c("--soloCBmatchWLtype", "1MM_multi_Nbase_pseudocounts"),
            "--soloUMIfiltering", "MultiGeneUMI_CR", "--soloUMIdedup", "1MM_CR",
            "--clipAdapterType", "CellRanger4", "--outFilterScoreMin", 30,
            "--soloFeatures", "Gene", "GeneFull", "Velocyto", "SJ",
            "--soloCellFilter", strsplit(params$cell_filter %||% "EmptyDrops_CR", " ")[[1]],
            "--soloStrand", params$strand %||% "Forward",
            "--outSAMtype", if (keep_bam) c("BAM", "SortedByCoordinate") else "None",
            # memory for sorting the BAM: STAR's default (the index size) is too small for small genomes / many threads
            if (keep_bam) c("--limitBAMsortRAM", format(as.numeric(params$bam_sort_ram_gb %||% 8) * 1e9, scientific = FALSE),
                            "--outBAMsortingBinsN", 100),
            if (keep_bam) c("--outSAMattributes", "NH", "HI", "nM", "AS", "CR", "UR", "CB", "UB", "GX", "GN", "sS", "sQ", "sM"),
            "--outFileNamePrefix", shQuote(paste0(sd, "/")))
  log_info(sprintf("  %s: STARsolo on %d lane(s) ...", s, length(r1)))
  t0 <- Sys.time()
  code <- system2(star, args, stdout = file.path(sd, "star.log"), stderr = file.path(sd, "star.log"))
  if (code != 0) fail("STARsolo failed for ", s, "; see ", file.path(STEP, s, "star.log"), ":\n", paste(tail(readLines(file.path(sd, "star.log")), 8), collapse = "\n"))
  unlink(file.path(sd, "_STARtmp"), recursive = TRUE)
  filt <- file.path(sd, "Solo.out", count_feature, "filtered")
  link <- file.path(out_dir, "counts", s)
  unlink(link); file.symlink(normalizePath(filt), link)
  sm <- tryCatch(utils::read.csv(file.path(sd, "Solo.out", count_feature, "Summary.csv"), header = FALSE, stringsAsFactors = FALSE),
                 error = function(e) NULL)
  getv <- function(k) { if (is.null(sm)) return(NA); v <- sm$V2[sm$V1 == k]; if (length(v)) suppressWarnings(as.numeric(v[1])) else NA }
  rows[[s]] <- data.frame(sample = s, reads = getv("Number of Reads"), valid_barcodes = getv("Reads With Valid Barcodes"),
                          saturation = getv("Sequencing Saturation"), mapped_unique = getv("Reads Mapped to Genome: Unique"),
                          in_genes = getv(if (count_feature == "Gene") "Reads Mapped to Gene: Unique Gene" else "Reads Mapped to GeneFull: Unique GeneFull"),
                          cells = getv("Estimated Number of Cells"), umis_per_cell = getv("UMIs in Cells") / max(1, getv("Estimated Number of Cells")),
                          genes_per_cell = getv(if (count_feature == "Gene") "Median Gene per Cell" else "Median GeneFull per Cell"),
                          minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), stringsAsFactors = FALSE)
  log_info(sprintf("    %s cells, %.0f%% valid barcodes, %.0f%% mapped uniquely, %.0f%% in genes, saturation %.0f%% (%.1f min)",
                   format(rows[[s]]$cells, big.mark = ","), 100 * rows[[s]]$valid_barcodes, 100 * rows[[s]]$mapped_unique,
                   100 * rows[[s]]$in_genes, 100 * rows[[s]]$saturation, rows[[s]]$minutes))
}
R <- do.call(rbind, rows)
utils::write.csv(R, file.path(out_dir, "reads_per_sample.csv"), row.names = FALSE)
flags <- list()
for (i in seq_len(nrow(R))) {
  if (isTRUE(R$valid_barcodes[i] < 0.7)) flags[[length(flags) + 1]] <- sprintf("%s: only %.0f%% of reads have a valid barcode (expected > 85%%): wrong chemistry or whitelist, or R1/R2 swapped?", R$sample[i], 100 * R$valid_barcodes[i])
  if (isTRUE(R$mapped_unique[i] < 0.5)) flags[[length(flags) + 1]] <- sprintf("%s: only %.0f%% of reads map uniquely: wrong species or genome?", R$sample[i], 100 * R$mapped_unique[i])
  if (isTRUE(R$in_genes[i] < 0.3)) flags[[length(flags) + 1]] <- sprintf("%s: only %.0f%% of reads fall in genes%s", R$sample[i], 100 * R$in_genes[i],
                                                                        if (count_feature == "Gene") " (single nuclei? then assay: nuclei counts introns too)" else "")
}
for (f in flags) log_warn(f)
write_json_file(list(tool = paste("STARsolo", star_version), chemistry = chem, umi_length = umi_len,
                     whitelist = if (identical(wl, "none")) "none" else basename(wl), star_index = idx,
                     count_feature = count_feature, assay = params$assay %||% "cells", bam_kept = keep_bam,
                     cell_filter = params$cell_filter %||% "EmptyDrops_CR", samples = samples,
                     input_dir = file.path(out_dir, "counts"), flags = flags),
                file.path(out_dir, "reads_summary.json"))
write_step_provenance(run_dir, STEP, started, params_used = params[intersect(c("fastq_dir", "chemistry", "barcode_whitelist", "star_index",
                      "genome_fasta", "gtf", "assay", "cell_filter", "keep_bam", "threads"), names(params))], outputs = list.files(out_dir))
log_info("Counts for SC01: ", file.path(STEP, "counts"))
