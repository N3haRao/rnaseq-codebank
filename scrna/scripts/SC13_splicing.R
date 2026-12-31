#!/usr/bin/env Rscript
# =============================================================================
# SC13_splicing.R  --  splicing differences per cell type (pseudobulk junction usage)
# =============================================================================
# STARsolo (step SC00) counts, for every cell, the reads that span each splice junction. Here the junction reads of
# each cell type are summed per sample (pseudobulk, as SC09 does for genes), junctions are assigned to genes
# (GTF), and for each cell type edgeR's diffSpliceDGE asks whether the junctions of a gene change their share of
# the gene's junction reads between the groups (design ~ covariates + condition; samples are the replicates).
# Gene-level FDR (Simes) and junction-level FDR are reported, with each junction's share per group
# ("percent used", like PSI).
# Limits, said in the outputs: 10x 3' (and 5') reads cover mostly one end of each transcript, so only junctions
# near that end are seen and many genes have too few junction reads to test; full-length protocols (Smart-seq2/3)
# see far more. For a few cell types and many samples, the bulk splicing tools of the code bank (rMATS, MAJIQ,
# SUPPA on sorted populations) remain the stronger design.
#
# Outputs (in <run_dir>/SC13_splicing/): splicing_genes_all.csv (gene level, every cell type),
# splicing_genes_significant.csv, splicing_junctions_all.csv.gz (junction level, with percent used per group),
# junctions_per_cell_type.png, splicing_summary.json
# =============================================================================

REPO_ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "scrna/scripts/x"), "..", ".."))
})
source(file.path(REPO_ROOT, "R", "utils.R"))
source(file.path(REPO_ROOT, "scrna", "R", "scrna_utils.R"))
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(edgeR); library(GenomicRanges); library(ggplot2) })

STEP <- "SC13_splicing"
started <- Sys.time()
params <- load_scrna_params(step_args()$run_dir)
run_dir <- params$run_dir
out_dir <- step_dir(run_dir, STEP)
cond <- params$condition; ref <- params$reference_level; test <- params$test_level; covs <- params$covariates
log_info(sprintf("Step SC13: splicing per cell type (junction usage, edgeR %s diffSpliceDGE), %s vs %s", as.character(packageVersion("edgeR")), test, ref))
skip <- function(why) {
  log_warn("Not run: ", why)
  write_json_file(list(run = FALSE, reason = why), file.path(out_dir, "splicing_summary.json"))
  write_step_provenance(run_dir, STEP, started, params_used = params[c("splicing", "sj_min_reads")], outputs = list.files(out_dir))
  quit(save = "no", status = 0)
}
if (identical(params$splicing, "no") || isFALSE(params$splicing)) skip("splicing: no.")
rs <- read_json_file(file.path(run_dir, "SC00_reads", "reads_summary.json"))
if (is.null(rs)) skip("no per-cell junction counts: they come from STARsolo, when the run starts from FASTQ files (fastq_dir).")
if (!isTRUE(params$de_possible)) skip(sprintf("needs at least %d samples per group.", params$pb_min_samples))
gtf <- params$gtf
if (is.null(gtf) || !file.exists(gtf)) skip("no gtf: needed to assign junctions to genes.")

# ---- genes from the GTF ------------------------------------------------------------------------------------
gr <- rtracklayer::import(gtf)
gr <- gr[gr$type == "exon"]
gname <- if (!is.null(gr$gene_name)) ifelse(is.na(gr$gene_name), gr$gene_id, gr$gene_name) else gr$gene_id
genes <- unlist(range(split(gr, paste(gr$gene_id, gname, sep = "|"))))
genes$gene_id <- sub("\\|.*", "", names(genes)); genes$gene <- sub("^[^|]*\\|", "", names(genes))

# ---- cells and their junction reads, summed per cell type and sample ------------------------------------------
obj <- load_sc(run_dir, STEP)
md <- obj[[]]
use <- md[[cond]] %in% c(ref, test) & md$cell_type != "unassigned"
md <- md[use, , drop = FALSE]
bc_of <- substring(rownames(md), nchar(as.character(md$sample)) + 2)
pb <- NULL; jinfo <- NULL
for (s in unique(md$sample)) {
  d <- file.path(run_dir, "SC00_reads", s, "Solo.out", "SJ", "raw")
  if (!dir.exists(d)) skip(paste("no junction counts for sample", s))
  f <- utils::read.delim(file.path(d, "features.tsv"), header = FALSE, stringsAsFactors = FALSE)
  m <- as(Matrix::readMM(file.path(d, "matrix.mtx")), "CsparseMatrix")
  b <- sub("-1$", "", readLines(file.path(d, "barcodes.tsv")))
  key <- paste(f[[1]], f[[2]], f[[3]], sep = ":")
  if (is.null(jinfo)) jinfo <- f else jinfo <- rbind(jinfo, f[!key %in% paste(jinfo[[1]], jinfo[[2]], jinfo[[3]], sep = ":"), , drop = FALSE])
  rownames(m) <- key
  here <- md$sample == s
  col <- match(sub("-1$", "", bc_of[here]), b)
  if (mean(is.na(col)) > 0.5) skip(sprintf("sample %s: most cells are missing from the junction counts (barcodes differ)", s))
  ct <- md$cell_type[here][!is.na(col)]
  sums <- sum_by_group(m[, col[!is.na(col)], drop = FALSE], paste(ct, s, sep = "@@"))
  pb <- if (is.null(pb)) sums else {
    allr <- union(rownames(pb), rownames(sums))
    grow <- function(x) { miss <- setdiff(allr, rownames(x)); if (length(miss)) x <- rbind(x, Matrix(0, length(miss), ncol(x), sparse = TRUE, dimnames = list(miss, colnames(x)))); x[allr, , drop = FALSE] }
    cbind(grow(pb), grow(sums))
  }
}
jkey <- paste(jinfo[[1]], jinfo[[2]], jinfo[[3]], sep = ":")
strand <- if (ncol(jinfo) >= 4) c("*", "+", "-")[pmin(pmax(as.integer(jinfo[[4]]), 0), 2) + 1] else rep("*", nrow(jinfo))
jr <- GRanges(jinfo[[1]], IRanges(as.integer(jinfo[[2]]), as.integer(jinfo[[3]])), strand = strand)
names(jr) <- jkey
hits <- findOverlaps(jr, genes, type = "within", ignore.strand = FALSE)
one <- as.integer(names(which(table(queryHits(hits)) == 1)))          # junctions inside exactly one gene
hits <- hits[queryHits(hits) %in% one]
jgene <- setNames(rep(NA_character_, length(jr)), jkey)
jgene[queryHits(hits)] <- genes$gene[subjectHits(hits)]
log_info(sprintf("%d junctions seen; %d inside exactly one gene", length(jr), sum(!is.na(jgene))))

# ---- per cell type: diffSpliceDGE ---------------------------------------------------------------------------
samp <- unique(md[, c("sample", cond, covs), drop = FALSE]); rownames(samp) <- samp$sample
cell_n <- table(md$cell_type, md$sample)
gene_rows <- list(); junc_rows <- list(); summary_ct <- list(); not_tested <- list()
for (ct in rownames(cell_n)) {
  ok_s <- colnames(cell_n)[cell_n[ct, ] >= params$pb_min_cells]
  sd <- samp[ok_s, , drop = FALSE]
  if (min(sum(sd[[cond]] == ref), sum(sd[[cond]] == test)) < params$pb_min_samples) {
    not_tested[[ct]] <- "too few samples with enough cells"; next
  }
  cols <- paste(ct, ok_s, sep = "@@")
  cols <- cols[cols %in% colnames(pb)]
  y <- as.matrix(pb[, cols, drop = FALSE]); colnames(y) <- sub(".*@@", "", cols)
  y <- y[!is.na(jgene[rownames(y)]), , drop = FALSE]
  ns <- params$min_samples %||% min(table(sd[colnames(y), cond]))
  y <- y[rowSums(y >= params$sj_min_reads) >= ns, , drop = FALSE]
  g <- jgene[rownames(y)]
  multi <- names(which(table(g) >= 2))
  y <- y[g %in% multi, , drop = FALSE]; g <- jgene[rownames(y)]
  if (length(unique(g)) < 1 || nrow(y) < 2) { not_tested[[ct]] <- "no gene with two or more junctions passing sj_min_reads"; next }
  meta <- sd[colnames(y), , drop = FALSE]
  meta[[cond]] <- factor(meta[[cond]], levels = c(ref, test))
  use_covs <- covs[vapply(covs, function(cv) length(unique(meta[[cv]])) > 1, logical(1))]
  fml <- as.formula(paste("~", paste(c(sprintf("`%s`", use_covs), sprintf("`%s`", cond)), collapse = " + ")))
  design <- model.matrix(fml, meta)
  if (qr(design)$rank < ncol(design) || nrow(design) <= ncol(design)) {
    design <- model.matrix(as.formula(sprintf("~ `%s`", cond)), meta); use_covs <- character(0)
  }
  dge <- DGEList(y, genes = data.frame(gene = g, junction = rownames(y)))
  dge <- calcNormFactors(dge)
  dge <- estimateDisp(dge, design)
  fit <- glmQLFit(dge, design, robust = TRUE)
  sp <- diffSpliceDGE(fit, coef = ncol(design), geneid = "gene", exonid = "junction", verbose = FALSE)
  tg <- topSpliceDGE(sp, test = "Simes", n = Inf)
  te <- topSpliceDGE(sp, test = "exon", n = Inf)
  # percent used: junction reads / all tested junction reads of the gene, per group (pooled samples)
  pu <- function(lv) {
    cs <- rowSums(y[, meta[[cond]] == lv, drop = FALSE]); tot <- tapply(cs, g, sum)
    setNames(100 * as.numeric(cs) / as.numeric(tot[g]), rownames(y))
  }
  te$percent_used_ref <- pu(ref)[te$junction]; te$percent_used_test <- pu(test)[te$junction]
  te$delta_percent <- te$percent_used_test - te$percent_used_ref
  te$cell_type <- ct
  tg$cell_type <- ct
  big <- tapply(abs(te$delta_percent), te$gene, max)
  tg$max_delta_percent <- as.numeric(big[tg$gene])
  tg$significant <- tg$FDR < params$splicing_fdr_cutoff
  gene_rows[[ct]] <- tg; junc_rows[[ct]] <- te
  summary_ct[[ct]] <- list(samples = ncol(y), genes_tested = nrow(tg), junctions_tested = nrow(te), n_significant = sum(tg$significant),
                           design = deparse(fml))
  log_info(sprintf("  %s: %d genes (%d junctions) tested, %d with a significant change", ct, nrow(tg), nrow(te), sum(tg$significant)))
}
if (!length(gene_rows)) skip(paste("no cell type could be tested:", paste(sprintf("%s (%s)", names(not_tested), unlist(not_tested)), collapse = "; ")))
G <- do.call(rbind, gene_rows); J <- do.call(rbind, junc_rows)
names(G)[names(G) == "P.Value"] <- "p"; names(J)[names(J) == "P.Value"] <- "p"
G <- G[order(G$FDR, G$p), c("cell_type", "gene", setdiff(names(G), c("cell_type", "gene")))]
J <- J[order(J$cell_type, J$gene, J$FDR), c("cell_type", "gene", "junction", setdiff(names(J), c("cell_type", "gene", "junction")))]
write_table(G, file.path(out_dir, "splicing_genes_all.csv"))
write_table(G[G$significant, , drop = FALSE], file.path(out_dir, "splicing_genes_significant.csv"))
data.table::fwrite(J, file.path(out_dir, "splicing_junctions_all.csv.gz"))
cnt <- data.frame(cell_type = names(summary_ct), tested = vapply(summary_ct, `[[`, 0, "genes_tested"),
                  significant = vapply(summary_ct, function(x) as.numeric(x$n_significant), 0))
p <- ggplot(cnt, aes(reorder(cell_type, tested))) + geom_col(aes(y = tested), fill = "grey80") + geom_col(aes(y = significant), fill = "#D55E00") +
  coord_flip() + labs(x = NULL, y = "genes tested (grey) / with a splicing change (orange)") + theme_codebank()
save_plot(p, file.path(out_dir, "junctions_per_cell_type.png"), width = 7, height = 1.2 + 0.4 * nrow(cnt))
write_json_file(list(run = TRUE, method = sprintf("STARsolo per-cell junction counts summed per sample and cell type; edgeR %s diffSpliceDGE (quasi-likelihood), gene-level Simes FDR",
                                                  as.character(packageVersion("edgeR"))),
                     comparison = sprintf("%s vs %s", test, ref), fdr_cutoff = params$splicing_fdr_cutoff, cell_types = summary_ct, not_tested = not_tested,
                     limits = "3' / 5' tag data see only junctions near one end of each transcript; untested genes are not evidence of no change."),
                file.path(out_dir, "splicing_summary.json"))
write_step_provenance(run_dir, STEP, started, params_used = params[c("sj_min_reads", "splicing_fdr_cutoff", "pb_min_cells", "pb_min_samples")],
                      outputs = list.files(out_dir))
