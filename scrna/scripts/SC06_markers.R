#!/usr/bin/env Rscript
# =============================================================================
# SC06_markers.R  --  marker genes of each cluster
# =============================================================================
# Genes higher in a cluster than in all other cells (Seurat FindAllMarkers, Wilcoxon
# rank-sum test, positive markers only, expressed in >= marker_min_pct of the
# cluster's cells, log2FC >= marker_min_log2fc; at most marker_max_cells cells per
# cluster, sampled). Markers describe clusters (for naming cell types and checking
# the reference labels of SC07). They are not differential expression between the
# groups: that is SC09, on pseudobulk counts per sample.
#
# Outputs (in <run_dir>/SC06_markers/): markers_all.csv, markers_top.csv, marker_summary.json,
# markers_dotplot.png
# =============================================================================

REPO_ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "scrna/scripts/x"), "..", ".."))
})
source(file.path(REPO_ROOT, "R", "utils.R"))
source(file.path(REPO_ROOT, "scrna", "R", "scrna_utils.R"))
suppressPackageStartupMessages({ library(Seurat); library(ggplot2) })

STEP <- "SC06_markers"
started <- Sys.time()
params <- load_scrna_params(step_args()$run_dir)
run_dir <- params$run_dir
out_dir <- step_dir(run_dir, STEP)
obj <- load_sc(run_dir, STEP)
set.seed(params$seed)
Idents(obj) <- "cluster"
if (DefaultAssay(obj) == "SCT") obj <- PrepSCTFindMarkers(obj, verbose = FALSE)
log_info(sprintf("Step SC06: marker genes of %d clusters", nlevels(obj$cluster)))

mk <- with_logged_warnings(FindAllMarkers(obj, only.pos = TRUE, min.pct = params$marker_min_pct, logfc.threshold = params$marker_min_log2fc,
                                          max.cells.per.ident = params$marker_max_cells, random.seed = params$seed, verbose = FALSE))
if (!nrow(mk)) fail("No marker genes found with these settings.")
mk <- mk[order(mk$cluster, mk$p_val_adj, -mk$avg_log2FC), ]
mk <- data.frame(cluster = mk$cluster, gene = mk$gene, avg_log2FC = signif(mk$avg_log2FC, 4), pct_in_cluster = mk$pct.1, pct_other = mk$pct.2,
                 pvalue = mk$p_val, padj = mk$p_val_adj)
write_table(mk, file.path(out_dir, "markers_all.csv"))
n <- as.integer(params$n_top_markers)
top <- do.call(rbind, lapply(split(mk, mk$cluster), function(d) head(d[d$padj < 0.05, ], n)))
write_table(top, file.path(out_dir, "markers_top.csv"))
write_json_file(list(method = "Seurat FindAllMarkers, Wilcoxon rank-sum, positive markers, one cluster vs all other cells",
                     min_pct = params$marker_min_pct, min_log2fc = params$marker_min_log2fc,
                     top_markers = lapply(split(top$gene, top$cluster), function(g) head(g, 5))),
                file.path(out_dir, "marker_summary.json"))

genes <- unique(unlist(lapply(split(top$gene, top$cluster), function(g) head(g, 3))))
p <- DotPlot(obj, features = genes, group.by = "cluster") + RotatedAxis() + theme(axis.text.x = element_text(size = 7)) +
  labs(x = NULL, y = "cluster", title = "Top 3 marker genes per cluster")
save_plot(p, file.path(out_dir, "markers_dotplot.png"), width = max(7, 0.22 * length(genes) + 3), height = max(4, 0.3 * nlevels(obj$cluster) + 2))
# the numbers behind the dot plot (v0.9.0): average expression (scaled across clusters) and % of cells expressing
dd <- p$data
write_table(data.frame(gene = as.character(dd$features.plot), cluster = as.character(dd$id), avg_exp = signif(dd$avg.exp, 4),
                       avg_exp_scaled = signif(dd$avg.exp.scaled, 4), pct_exp = round(dd$pct.exp, 2)),
            file.path(out_dir, "markers_dotplot.csv"))

# normalised expression of every gene in every cell, for gene lookups on the site (v0.9.0). Plain little-endian
# binary files, readable without HDF5, one compressed sparse column per gene (CSC):
#   genes.txt, cells.txt; indptr.bin (int32, genes + 1); indices.bin (int32, 0-based cell); data.bin (float32).
# The cells of gene g are indices[indptr[g]:indptr[g+1]], with values data[indptr[g]:indptr[g+1]].
if (isTRUE(params$export_expression %||% TRUE)) {
  m <- SeuratObject::LayerData(obj, assay = DefaultAssay(obj), layer = "data")
  m <- methods::as(Matrix::t(m), "CsparseMatrix")          # cells x genes: one compressed column per gene
  if (length(m@x) >= 2^31 - 1) fail("Too many non-zero values for the expression export; set export_expression: false.")
  ed <- file.path(out_dir, "expression"); unlink(ed, recursive = TRUE); dir.create(ed)
  writeLines(colnames(m), file.path(ed, "genes.txt")); writeLines(rownames(m), file.path(ed, "cells.txt"))
  wb <- function(x, f) { con <- file(file.path(ed, f), "wb"); writeBin(x, con, size = 4, endian = "little"); close(con) }
  wb(as.integer(m@p), "indptr.bin"); wb(as.integer(m@i), "indices.bin"); wb(as.numeric(m@x), "data.bin")
  write_json_file(list(format = "CSC by gene, little-endian: indptr.bin int32 (genes + 1), indices.bin int32 (0-based cell), data.bin float32",
                       n_genes = ncol(m), n_cells = nrow(m), n_values = length(m@x),
                       values = if (DefaultAssay(obj) == "SCT") "SCTransform corrected log counts" else "log-normalised counts (LogNormalize, scale 10,000)"),
                  file.path(ed, "expression.json"))
  log_info(sprintf("Saved expression/: %d genes x %d cells, %.0f MB.", ncol(m), nrow(m),
                   sum(file.size(list.files(ed, full.names = TRUE))) / 1e6))
}

write_step_provenance(run_dir, STEP, started, params_used = params[c("marker_min_pct", "marker_min_log2fc", "marker_max_cells", "n_top_markers", "seed")],
                      packages = c("Seurat", "presto"), outputs = list.files(out_dir))
log_info(sprintf("Step SC06 done: %d marker genes (%d top).", nrow(mk), nrow(top)))
