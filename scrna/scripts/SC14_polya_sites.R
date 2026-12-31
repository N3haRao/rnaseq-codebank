#!/usr/bin/env Rscript
# =============================================================================
# SC14_polya_sites.R  --  alternative polyadenylation (APA) per cell type
# =============================================================================
# 10x 3' reads pile up just upstream of the poly(A) site each mRNA molecule ended at, so a gene with two or more
# poly(A) sites shows two or more piles near its end. From the STARsolo BAM (step SC00, cell / UMI / gene tags):
#   1. reads of called cells in each gene's 3' end (its last exons, plus up to apa_extend nt beyond the annotated end
#      for unannotated distal sites, stopping before the next gene on the same strand), one read per molecule;
#   2. sites found from the data, as in Sierra / scAPAtrap: the 3' ends of the reads of all cells are pooled per gene
#      and smoothed; each peak with >= apa_min_reads reads is a site (peaks closer than apa_window are merged);
#   3. reads assigned to the nearest site downstream within apa_window, counted per cell type and sample;
#   4. per cell type, edgeR diffSpliceDGE (sites of a gene as its "exons") asks whether the sites of a gene change
#      their share between the groups (design ~ covariates + condition, samples are the replicates); plus, for each
#      gene, the share of reads at its most upstream (proximal) site in each group: up in test = shorter 3' UTRs.
# Needs the BAM, which SC00 keeps when apa is on. Data from other 3' protocols (Drop-seq, Seq-Well) work the same;
# 5' and full-length data do not show poly(A) sites (skipped by setting apa: no).
#
# Outputs (in <run_dir>/SC14_polya_sites/): polya_sites.csv (sites found per gene), apa_genes_all.csv (gene level,
# every cell type), apa_genes_significant.csv, apa_sites_all.csv.gz (site level with shares per group),
# apa_proximal_shift.png, apa_summary.json
# =============================================================================

REPO_ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "scrna/scripts/x"), "..", ".."))
})
source(file.path(REPO_ROOT, "R", "utils.R"))
source(file.path(REPO_ROOT, "scrna", "R", "scrna_utils.R"))
suppressPackageStartupMessages({ library(Seurat); library(edgeR); library(GenomicRanges); library(GenomicAlignments); library(Rsamtools); library(ggplot2) })

STEP <- "SC14_polya_sites"
started <- Sys.time()
params <- load_scrna_params(step_args()$run_dir)
run_dir <- params$run_dir
out_dir <- step_dir(run_dir, STEP)
cond <- params$condition; ref <- params$reference_level; test <- params$test_level; covs <- params$covariates
win <- as.integer(params$apa_window %||% 300); ext <- as.integer(params$apa_extend %||% 1000)
log_info(sprintf("Step SC14: poly(A) site usage per cell type, %s vs %s", test, ref))
skip <- function(why) {
  log_warn("Not run: ", why)
  write_json_file(list(run = FALSE, reason = why), file.path(out_dir, "apa_summary.json"))
  write_step_provenance(run_dir, STEP, started, params_used = params[c("apa", "apa_window", "apa_min_reads")], outputs = list.files(out_dir))
  quit(save = "no", status = 0)
}
if (identical(params$apa, "no") || isFALSE(params$apa)) skip("apa: no.")
rs <- read_json_file(file.path(run_dir, "SC00_reads", "reads_summary.json"))
if (is.null(rs)) skip("needs the reads (BAM with cell and UMI tags): start the run from FASTQ files (fastq_dir).")
if (!isTRUE(rs$bam_kept)) skip("SC00 did not keep the BAM (keep_bam: no).")
if (!isTRUE(params$de_possible)) skip(sprintf("needs at least %d samples per group.", params$pb_min_samples))
gtf <- params$gtf
if (is.null(gtf) || !file.exists(gtf)) skip("no gtf.")

# ---- each gene's 3' end region -----------------------------------------------------------------------------
gr <- rtracklayer::import(gtf)
ex <- gr[gr$type == "exon"]
gname <- if (!is.null(ex$gene_name)) ifelse(is.na(ex$gene_name), ex$gene_id, ex$gene_name) else ex$gene_id
ex$gene <- gname
# last exon of each transcript (by strand), union per gene, extended past the gene end
tx_key <- ex$transcript_id %||% ex$gene_id
o <- order(tx_key, ifelse(as.character(strand(ex)) == "-", start(ex), -end(ex)))    # 3'-most exon first in each transcript
last <- ex[o][!duplicated(tx_key[o])]
reg <- reduce(split(last, last$gene))
reg <- unlist(reg)
reg$gene <- names(reg)
# extend at the 3' end (strand-aware), but never into the next gene on the same strand
body <- unlist(range(split(ex, ex$gene)))
nxt <- precede(reg, body)
gap <- rep(Inf, length(reg))
ok <- !is.na(nxt)
gap[ok] <- distance(reg[ok], body[nxt[ok]])
reg <- resize(reg, width(reg) + as.integer(pmax(0, pmin(ext, gap - 1))), fix = "start")
gid <- unique(data.frame(gene = ex$gene, gene_id = ex$gene_id))
reg$gene_id <- gid$gene_id[match(reg$gene, gid$gene)]
names(reg) <- NULL
log_info(sprintf("%d genes: 3' regions from the last exons, extended by %d nt", length(unique(reg$gene)), ext))

# ---- reads of called cells: one per molecule, its 3' end ------------------------------------------------------------
obj <- load_sc(run_dir, STEP)
md <- obj[[]]
use <- md[[cond]] %in% c(ref, test) & md$cell_type != "unassigned"
md <- md[use, , drop = FALSE]
md$barcode <- sub("-1$", "", substring(rownames(md), nchar(as.character(md$sample)) + 2))
ends_all <- list()
for (s in unique(md$sample)) {
  bam <- file.path(run_dir, "SC00_reads", s, "Aligned.sortedByCoord.out.bam")
  if (!file.exists(bam)) skip(paste("no BAM for sample", s))
  if (!file.exists(paste0(bam, ".bai"))) indexBam(bam)
  cells_s <- md[md$sample == s, ]
  p <- ScanBamParam(which = reg, tag = c("CB", "UB"), mapqFilter = 255,
                    flag = scanBamFlag(isSecondaryAlignment = FALSE, isUnmappedQuery = FALSE))
  ga <- readGAlignments(bam, param = p, use.names = FALSE)
  if (!length(ga)) next
  cb <- mcols(ga)$CB; ub <- mcols(ga)$UB
  keep <- !is.na(cb) & cb %in% cells_s$barcode & !is.na(ub) & ub != "-"
  ga <- ga[keep]; cb <- cb[keep]; ub <- ub[keep]
  st <- as.character(strand(ga))
  end3 <- ifelse(st == "+", end(ga), start(ga))                   # the read's 3' end on the gene's strand
  ov <- findOverlaps(GRanges(seqnames(ga), IRanges(end3, width = 1), strand = st), reg, ignore.strand = FALSE)
  ov <- ov[!duplicated(queryHits(ov))]
  d <- data.frame(gene = reg$gene[subjectHits(ov)], chrom = as.character(seqnames(ga))[queryHits(ov)], strand = st[queryHits(ov)],
                  pos = end3[queryHits(ov)], cb = cb[queryHits(ov)], ub = ub[queryHits(ov)], stringsAsFactors = FALSE)
  # one read per molecule: the most downstream 3' end of its reads (closest to the site)
  d <- d[order(d$gene, d$cb, d$ub, ifelse(d$strand == "+", -d$pos, d$pos)), ]
  d <- d[!duplicated(d[, c("gene", "cb", "ub")]), ]
  d$cell_type <- cells_s$cell_type[match(d$cb, cells_s$barcode)]
  d$sample <- s
  ends_all[[s]] <- d[, c("gene", "chrom", "strand", "pos", "cell_type", "sample")]
  log_info(sprintf("  %s: %s molecules in 3' regions", s, format(nrow(d), big.mark = ",")))
}
E <- do.call(rbind, ends_all)
if (is.null(E) || !nrow(E)) skip("no reads of called cells in genes' 3' regions.")

# ---- sites from the data: peaks of read 3' ends (all cells pooled) ----------------------------------------------------
bin <- 10L
find_sites <- function(pos, strand) {
  # coverage of 3' ends in 10-nt bins, smoothed over the window; local maxima >= apa_min_reads; merge within win
  x <- if (strand == "+") pos else -pos                         # work in transcript direction
  lo <- min(x); h <- tabulate((x - lo) %/% bin + 1L)
  k <- max(1L, win %/% bin)
  sm <- stats::filter(c(rep(0, k), h, rep(0, k)), rep(1, k), sides = 1)[seq_along(h) + k]
  sm[is.na(sm)] <- 0
  peaks <- which(sm >= params$apa_min_reads & sm == stats::ave(sm, (seq_along(sm) - 1L) %/% k, FUN = max))
  if (!length(peaks)) return(numeric(0))
  site <- lo + peaks * bin                                      # the right end of the window: the site (downstream edge)
  keep <- c(TRUE, diff(site) > win)
  site <- site[keep]
  # pooled reads per site: those within win upstream of it
  if (strand == "+") site else -site
}
sites <- list()
for (g in unique(E$gene)) {
  e <- E[E$gene == g, ]
  if (nrow(e) < params$apa_min_reads) next
  s <- find_sites(e$pos, e$strand[1])
  if (length(s)) sites[[g]] <- data.frame(gene = g, chrom = e$chrom[1], strand = e$strand[1], site_pos = s, stringsAsFactors = FALSE)
}
S <- do.call(rbind, sites)
S <- S[order(S$gene, ifelse(S$strand == "+", S$site_pos, -S$site_pos)), ]
S$site <- paste0(S$gene, ":", S$chrom, ":", S$site_pos, ":", S$strand)
S$rank_in_gene <- stats::ave(seq_len(nrow(S)), S$gene, FUN = seq_along)          # 1 = most proximal (upstream)
S$n_sites_in_gene <- stats::ave(seq_len(nrow(S)), S$gene, FUN = length)
write_table(S, file.path(out_dir, "polya_sites.csv"))
multi <- unique(S$gene[S$n_sites_in_gene >= 2])
log_info(sprintf("%d sites found in %d genes; %d genes with two or more sites", nrow(S), length(unique(S$gene)), length(multi)))
if (!length(multi)) skip("no gene with two or more poly(A) sites found.")

# ---- assign each molecule to the nearest site downstream within the window -------------------------------------------
E <- E[E$gene %in% multi, ]
E$site <- NA_character_
for (g in multi) {
  ii <- which(E$gene == g); sg <- S[S$gene == g, ]
  x <- if (sg$strand[1] == "+") E$pos[ii] else -E$pos[ii]
  sx <- if (sg$strand[1] == "+") sg$site_pos else -sg$site_pos
  j <- findInterval(x, sx, left.open = TRUE) + 1L                # first site at or after the read end
  ok <- j <= length(sx)
  dist <- rep(Inf, length(ii)); dist[ok] <- sx[j[ok]] - x[ok]
  good <- ok & dist <= win
  E$site[ii[good]] <- sg$site[j[good]]
}
E <- E[!is.na(E$site), ]
cnt <- as.matrix(table(E$site, paste(E$cell_type, E$sample, sep = "@@")))
site_gene <- S$gene[match(rownames(cnt), S$site)]

# ---- per cell type: diffSpliceDGE over sites ------------------------------------------------------------------
samp <- unique(md[, c("sample", cond, covs), drop = FALSE]); rownames(samp) <- samp$sample
cell_n <- table(md$cell_type, md$sample)
gene_rows <- list(); site_rows <- list(); summ <- list(); not_tested <- list()
for (ct in rownames(cell_n)) {
  ok_s <- colnames(cell_n)[cell_n[ct, ] >= params$pb_min_cells]
  sd <- samp[ok_s, , drop = FALSE]
  if (min(sum(sd[[cond]] == ref), sum(sd[[cond]] == test)) < params$pb_min_samples) { not_tested[[ct]] <- "too few samples with enough cells"; next }
  cols <- intersect(paste(ct, ok_s, sep = "@@"), colnames(cnt))
  y <- cnt[, cols, drop = FALSE]; colnames(y) <- sub(".*@@", "", cols)
  ns <- params$min_samples %||% min(table(sd[colnames(y), cond]))
  y <- y[rowSums(y >= 5) >= ns, , drop = FALSE]
  g <- site_gene[match(rownames(y), rownames(cnt))]
  two <- names(which(table(g) >= 2)); y <- y[g %in% two, , drop = FALSE]; g <- g[g %in% two]
  if (nrow(y) < 2) { not_tested[[ct]] <- "no gene with two sites with enough reads"; next }
  meta <- sd[colnames(y), , drop = FALSE]
  meta[[cond]] <- factor(meta[[cond]], levels = c(ref, test))
  use_covs <- covs[vapply(covs, function(cv) length(unique(meta[[cv]])) > 1, logical(1))]
  fml <- as.formula(paste("~", paste(c(sprintf("`%s`", use_covs), sprintf("`%s`", cond)), collapse = " + ")))
  design <- model.matrix(fml, meta)
  if (qr(design)$rank < ncol(design) || nrow(design) <= ncol(design)) design <- model.matrix(as.formula(sprintf("~ `%s`", cond)), meta)
  dge <- calcNormFactors(DGEList(y, genes = data.frame(gene = g, site = rownames(y))))
  dge <- estimateDisp(dge, design)
  fit <- glmQLFit(dge, design, robust = TRUE)
  sp <- diffSpliceDGE(fit, coef = ncol(design), geneid = "gene", exonid = "site", verbose = FALSE)
  tg <- topSpliceDGE(sp, test = "Simes", n = Inf); te <- topSpliceDGE(sp, test = "exon", n = Inf)
  share <- function(lv) { cs <- rowSums(y[, meta[[cond]] == lv, drop = FALSE]); tot <- tapply(cs, g, sum); setNames(as.numeric(cs) / as.numeric(tot[g]), rownames(y)) }
  te$share_ref <- share(ref)[te$site]; te$share_test <- share(test)[te$site]
  te$rank_in_gene <- S$rank_in_gene[match(te$site, S$site)]
  te$cell_type <- ct; tg$cell_type <- ct
  # proximal share: the most upstream tested site of each gene
  prox <- te[order(te$gene, te$rank_in_gene), ]; prox <- prox[!duplicated(prox$gene), ]
  tg$proximal_share_ref <- prox$share_ref[match(tg$gene, prox$gene)]
  tg$proximal_share_test <- prox$share_test[match(tg$gene, prox$gene)]
  tg$proximal_shift <- tg$proximal_share_test - tg$proximal_share_ref
  tg$significant <- tg$FDR < params$apa_fdr_cutoff
  tg$direction <- ifelse(!tg$significant, "", ifelse(tg$proximal_shift > 0, sprintf("shorter 3' end in %s", test), sprintf("longer 3' end in %s", test)))
  gene_rows[[ct]] <- tg; site_rows[[ct]] <- te
  summ[[ct]] <- list(samples = ncol(y), genes_tested = nrow(tg), sites_tested = nrow(te), n_significant = sum(tg$significant),
                     shorter = sum(tg$significant & tg$proximal_shift > 0), longer = sum(tg$significant & tg$proximal_shift < 0))
  log_info(sprintf("  %s: %d genes tested, %d with a change in site usage", ct, nrow(tg), sum(tg$significant)))
}
if (!length(gene_rows)) skip(paste("no cell type could be tested:", paste(sprintf("%s (%s)", names(not_tested), unlist(not_tested)), collapse = "; ")))
G <- do.call(rbind, gene_rows); J <- do.call(rbind, site_rows)
names(G)[names(G) == "P.Value"] <- "p"; names(J)[names(J) == "P.Value"] <- "p"
G <- G[order(G$FDR, G$p), c("cell_type", "gene", setdiff(names(G), c("cell_type", "gene")))]
write_table(G, file.path(out_dir, "apa_genes_all.csv"))
write_table(G[G$significant, , drop = FALSE], file.path(out_dir, "apa_genes_significant.csv"))
data.table::fwrite(J[, c("cell_type", "gene", "site", setdiff(names(J), c("cell_type", "gene", "site")))], file.path(out_dir, "apa_sites_all.csv.gz"))
pl <- G; pl$label <- ifelse(pl$significant, pl$gene, NA)
p <- ggplot(pl, aes(proximal_shift, -log10(p), colour = significant)) + geom_point() +
  ggrepel::geom_text_repel(aes(label = label), size = 3, na.rm = TRUE) + facet_wrap(~cell_type) +
  scale_colour_manual(values = c(`FALSE` = "grey70", `TRUE` = "#D55E00"), guide = "none") +
  labs(x = sprintf("change in proximal site share (%s - %s); > 0: shorter 3' ends", test, ref), y = "-log10 p") + theme_codebank()
save_plot(p, file.path(out_dir, "apa_proximal_shift.png"), width = 9, height = 4)
write_json_file(list(run = TRUE, method = sprintf("Poly(A) sites from peaks of read 3' ends in each gene's 3' region (window %d nt); molecules counted per site, cell type and sample; edgeR %s diffSpliceDGE over the sites of each gene, Simes FDR",
                                                  win, as.character(packageVersion("edgeR"))),
                     comparison = sprintf("%s vs %s", test, ref), sites_found = nrow(S), genes_with_two_or_more_sites = length(multi),
                     cell_types = summ, not_tested = not_tested),
                file.path(out_dir, "apa_summary.json"))
write_step_provenance(run_dir, STEP, started, params_used = params[c("apa_window", "apa_min_reads", "apa_extend", "apa_fdr_cutoff")],
                      outputs = list.files(out_dir))
