#!/usr/bin/env Rscript
# =============================================================================
# R04_splicing_outliers.R  --  splice junctions used abnormally in one person (FRASER 2)
# =============================================================================
# FRASER 2 (Scheller et al. 2023) measures, for every intron, the Intron Jaccard Index: the split reads of
# that intron over all reads at its donor and acceptor sites (other introns and reads straight through the
# site). Like OUTRIDER, it learns what is normal for each sample from the cohort (autoencoder) and tests
# every intron in every sample (beta-binomial); p values are combined per gene. An outlier: gene-level FDR <
# fraser_padj, |change in Jaccard| >= fraser_delta_jaccard and >= fraser_min_reads split reads.
# Input: FRASER raw count tables (junctions + splice sites), junctions only (intron retention is then not
# measured), or BAM files (counted here).
# Outputs: fraser_junctions.csv.gz (every tested intron in the probands), outliers.csv (gene level, all samples),
#          outliers_per_sample.csv, <proband>/splicing.csv, figures/<proband>_volcano.png, fds.rds, splicing_summary.json
# =============================================================================

REPO_ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "rare/scripts/x"), "..", ".."))
})
source(file.path(REPO_ROOT, "R", "utils.R"))
source(file.path(REPO_ROOT, "rare", "R", "rare_utils.R"))
suppressPackageStartupMessages({ library(ggplot2); library(FRASER) })

STEP <- "R04_splicing_outliers"
S <- rare_step_start(STEP, "Rare-disease step R04: splicing outliers (FRASER 2).")
params <- S$params; run_dir <- S$run_dir; out <- S$out
if (!isTRUE(params$do_splicing)) {
  write_json_file(list(ran = FALSE, reason = "no junction counts or BAM files for a large enough cohort (see the input check)"), file.path(out, "splicing_summary.json"))
  log_info("R04 skipped: no splicing analysis for this run"); quit(save = "no", status = 0)
}
fig <- step_dir(out, "figures")
set.seed(as.integer(params$seed))
bp <- BiocParallel::SerialParam()
samples <- read_rare_samples(run_dir)
gp <- file.path(run_dir, "R01_validate_inputs", "genes.csv.gz")
genes <- if (file.exists(gp)) read_table_file(gp) else NULL
src <- params$splice_source
wd <- file.path(out, "fraser_work")
# FRASER needs sample names that are valid R names (e.g. not "65937"): such names get a prefix inside FRASER
fr_name <- function(x) ifelse(make.names(x) == x, x, paste0("s_", x))
back <- setNames(samples$sample_id, fr_name(samples$sample_id))

if (src == "bam") {
  cd <- data.table::data.table(sampleID = fr_name(samples$sample_id), bamFile = samples$bam, pairedEnd = isTRUE(as.logical(params$paired_end)))
  fds <- FraserDataSet(colData = cd, workingDir = wd)
  strandSpecific(fds) <- as.integer(params$strand_specific)
  log_info("counting split and non-split reads in ", nrow(cd), " BAM files (this is the slow part)")
  fds <- countRNAData(fds, BPPARAM = bp)
} else {
  j <- data.table::fread(params$junction_counts_file)
  ids <- intersect(samples$sample_id, names(j))
  if (!"strand" %in% names(j)) j$strand <- "*"
  if (src == "count_tables") {
    s <- data.table::fread(params$site_counts_file)
  } else {
    # junctions only: splice sites from the junction ends, with no non-split reads (intron retention not measured)
    d <- unique(rbind(data.table::data.table(seqnames = j$seqnames, start = j$start - 1L, end = j$start, strand = j$strand, type = "Donor"),
                      data.table::data.table(seqnames = j$seqnames, start = j$end, end = j$end + 1L, strand = j$strand, type = "Acceptor")))
    d$spliceSiteID <- seq_len(nrow(d)); d$width <- 2L
    for (x in ids) d[[x]] <- 0L
    s <- d
    log_warn("no splice-site counts: Jaccard indices use split reads only (intron retention is not measured)")
  }
  keep_cols <- function(t) { t <- t[, c(setdiff(names(t), samples$sample_id), ids), with = FALSE]; data.table::setnames(t, ids, fr_name(ids)); t }
  fds <- FraserDataSet(colData = data.table::data.table(sampleID = fr_name(ids)), junctions = keep_cols(j), spliceSites = keep_cols(s), workingDir = wd)
}
fds <- calculatePSIValues(fds, types = "jaccard", BPPARAM = bp)
fds <- filterExpressionAndVariability(fds, minExpressionInOneSample = as.integer(params$fraser_min_expression), minDeltaPsi = 0, filter = TRUE, BPPARAM = bp)
log_info(sprintf("%d introns tested in %d samples", nrow(fds), ncol(fds)))

# genes from the GTF: an intron belongs to the gene(s) whose span contains it
annotated <- FALSE
if (!is.null(genes)) {
  gr_g <- GenomicRanges::GRanges(genes$chr, IRanges::IRanges(genes$start, genes$end), strand = genes$strand)
  annotate <- function(rr) {
    hits <- GenomicRanges::findOverlaps(rr, gr_g, type = "within", ignore.strand = TRUE)
    sym <- rep(NA_character_, length(rr))
    if (length(hits)) {
      lab <- tapply(genes$gene_name[S4Vectors::subjectHits(hits)], S4Vectors::queryHits(hits), function(z) paste(unique(z), collapse = ";"))
      sym[as.integer(names(lab))] <- lab
    }
    sym
  }
  rr_j <- rowRanges(fds, type = "jaccard")
  seqlv <- unique(as.character(GenomicRanges::seqnames(rr_j)))
  if (!any(seqlv %in% genes$chr) && any(paste0("chr", seqlv) %in% genes$chr)) GenomeInfoDb::seqlevels(gr_g) <- sub("^chr", "", GenomeInfoDb::seqlevels(gr_g))
  if (any(seqlv %in% unique(c(genes$chr, sub("^chr", "", genes$chr))))) {
    mcols(fds, type = "j")$hgnc_symbol <- annotate(rr_j)
    mcols(fds, type = "ss")$hgnc_symbol <- annotate(rowRanges(fds, type = "theta"))
    annotated <- TRUE
    log_info(sprintf("%.0f%% of tested introns lie in a gene of the GTF", 100 * mean(!is.na(mcols(fds, type = "j")$hgnc_symbol))))
  }
}
q <- params$fraser_encoding_dim
if (identical(q, "auto") || is.null(q)) {
  fds <- estimateBestQ(fds, type = "jaccard", useOHT = TRUE, BPPARAM = bp)
  q <- bestQ(fds, type = "jaccard")
  log_info("encoding dimension chosen by FRASER: q = ", q)
}
q <- as.integer(q)
fds <- FRASER(fds, q = c(jaccard = q), type = "jaccard", iterations = as.integer(params$fraser_iterations), BPPARAM = bp)
saveRDS(fds, file.path(out, "fds.rds"))

pc <- as.numeric(params$fraser_padj); dc <- as.numeric(params$fraser_delta_jaccard); mc <- as.integer(params$fraser_min_reads)
tidy <- function(r) {
  r <- as.data.frame(r)
  if (!nrow(r)) return(r)
  r$gene_name <- if ("hgncSymbol" %in% names(r)) r$hgncSymbol else if ("hgnc_symbol" %in% names(r)) r$hgnc_symbol else NA
  r$intron <- sprintf("%s:%d-%d", r$seqnames, r$start, r$end)
  r$sampleID <- unname(back[as.character(r$sampleID)])
  r
}
allj <- tidy(results(fds, all = TRUE, aggregate = FALSE, BPPARAM = bp))
pro <- intersect(unlist(params$probands), unname(back[colnames(fds)]))
allj$outlier_junction <- !is.na(allj$padjust) & allj$padjust < pc & abs(allj$deltaPsi) >= dc & allj$counts >= mc
data.table::fwrite(allj[allj$sampleID %in% pro, ], file.path(out, "fraser_junctions.csv.gz"))
if (annotated) {
  ag <- tidy(results(fds, aggregate = TRUE, padjCutoff = pc, deltaPsiCutoff = dc, minCount = mc, BPPARAM = bp))
  level <- "gene"
} else {
  ag <- allj[allj$outlier_junction, ]
  level <- "intron (no gene annotation: junction-level FDR)"
}
cand <- toupper(unlist(params$candidate_genes))
if (nrow(ag)) ag$candidate_gene <- vapply(strsplit(toupper(ifelse(is.na(ag$gene_name), "", ag$gene_name)), ";"), function(z) any(z %in% cand), TRUE)
out_cols <- intersect(c("sampleID", "gene_name", "intron", "seqnames", "start", "end", "strand", "pValue", "padjust",
                        "padjustGene", "pValueGene", "psiValue", "deltaPsi", "counts", "totalCounts", "meanCounts",
                        "nonsplitProportion", "candidate_gene"), names(ag))
write_table(ag[, out_cols, drop = FALSE], file.path(out, "outliers.csv"))
per <- as.data.frame(table(factor(ag$sampleID, levels = unname(back[colnames(fds)]))), stringsAsFactors = FALSE)
names(per) <- c("sample_id", "n_outliers"); per$role <- samples$role[match(per$sample_id, samples$sample_id)]
write_table(per, file.path(out, "outliers_per_sample.csv"))

for (s in pro) {
  r <- allj[allj$sampleID == s, ]
  dir.create(file.path(out, s), showWarnings = FALSE)
  write_table(r[order(r$pValue), intersect(c("gene_name", "intron", "pValue", "padjust", "psiValue", "deltaPsi", "counts", "totalCounts",
                                            "meanCounts", "nonsplitProportion", "outlier_junction"), names(r))], file.path(out, s, "splicing.csv"))
  r$lab <- ifelse(r$outlier_junction | rank(r$pValue) <= 5, ifelse(is.na(r$gene_name), r$intron, r$gene_name), NA)
  p <- ggplot(r, aes(deltaPsi, -log10(pValue))) + geom_point(aes(colour = outlier_junction), size = 1.2, alpha = 0.7) +
    scale_colour_manual(values = c(`FALSE` = "grey65", `TRUE` = "#D55E00"), labels = c("not an outlier", "outlier"), name = NULL) +
    geom_text(aes(label = lab), size = 2.9, vjust = -0.7, na.rm = TRUE, check_overlap = TRUE) +
    labs(x = "Change in Intron Jaccard Index (sample minus expected)", y = expression(-log[10]~italic(P)),
         title = paste("Splicing outliers:", s), subtitle = sprintf("%d introns tested; outlier = FDR < %s, |change| >= %s, >= %d reads", nrow(r), pc, dc, mc)) +
    theme_codebank(11)
  save_plot(p, file.path(fig, paste0(s, "_volcano.png")), 6.5, 5)
}
summ <- list(ran = TRUE, source = src, introns_tested = nrow(fds), cohort = ncol(fds), encoding_dim = q, level = level,
             cutoffs = list(padj = pc, delta_jaccard = dc, min_reads = mc),
             probands = lapply(setNames(pro, pro), function(s) {
               r <- ag[ag$sampleID == s, , drop = FALSE]
               list(n_outliers = nrow(r), top = head(lapply(seq_len(nrow(r)), function(i) list(gene = r$gene_name[i], intron = r$intron[i],
                    delta_jaccard = round(r$deltaPsi[i], 2), padj = signif(r$padjust[i], 3))), 10),
                    top_by_p = head(unique(na.omit(allj$gene_name[allj$sampleID == s][order(allj$pValue[allj$sampleID == s])])), 5))
             }))
write_json_file(summ, file.path(out, "splicing_summary.json"))
write_step_provenance(run_dir, STEP, S$started, params[c("fraser_padj", "fraser_delta_jaccard", "fraser_min_reads", "fraser_min_expression", "fraser_encoding_dim", "fraser_iterations")],
                      packages = c("FRASER", "ggplot2"), outputs = list.files(out, full.names = TRUE, recursive = FALSE),
                      notes = list(source = src, encoding_dim = q, introns_tested = nrow(fds)))
unlink(wd, recursive = TRUE)
log_info(sprintf("R04 finished: %d splicing outliers (%s level)", nrow(ag), level))
