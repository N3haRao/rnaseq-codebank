#!/usr/bin/env Rscript
# =============================================================================
# SC05_clusters.R  --  clusters and UMAP
# =============================================================================
# Shared-nearest-neighbour graph on the first n_pcs components of the embedding
# chosen in SC04 (harmony or pca), Louvain (or Leiden) clusters at
# cluster_resolution, and a UMAP of the same components for the figures.
# A cluster made almost only of one sample (> 80% of its cells) is flagged: it can be a
# real sample-specific population, or a sample effect the integration did not remove.
#
# Outputs (in <run_dir>/SC05_clusters/): cells.csv.gz (cell, sample, group, cluster, UMAP),
# clusters_per_sample.csv, cluster_summary.json, umap_clusters.png, umap_samples.png,
# umap_condition.png, sc.rds
# =============================================================================

REPO_ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "scrna/scripts/x"), "..", ".."))
})
source(file.path(REPO_ROOT, "R", "utils.R"))
source(file.path(REPO_ROOT, "scrna", "R", "scrna_utils.R"))
suppressPackageStartupMessages({ library(Seurat); library(ggplot2) })

STEP <- "SC05_clusters"
started <- Sys.time()
params <- load_scrna_params(step_args()$run_dir)
run_dir <- params$run_dir
out_dir <- step_dir(run_dir, STEP)
obj <- load_sc(run_dir, STEP)
set.seed(params$seed)
red <- obj@misc$scrna$reduction %||% "pca"; dims <- seq_len(obj@misc$scrna$n_pcs %||% params$n_pcs)
alg <- switch(params$cluster_algorithm, louvain = 1, leiden = 4, fail("cluster_algorithm must be louvain or leiden."))
log_info(sprintf("Step SC05: %s clusters (resolution %g) on %s 1-%d, %d cells", params$cluster_algorithm, params$cluster_resolution, red, max(dims), ncol(obj)))

obj <- FindNeighbors(obj, reduction = red, dims = dims, verbose = FALSE)
obj <- FindClusters(obj, resolution = params$cluster_resolution, algorithm = alg, random.seed = params$seed, verbose = FALSE)
# clusters numbered from 1 by size (Seurat numbers them from 0)
sizes <- sort(table(obj$seurat_clusters), decreasing = TRUE)
relabel <- setNames(as.character(seq_along(sizes)), names(sizes))
obj$cluster <- factor(unname(relabel[as.character(obj$seurat_clusters)]), levels = as.character(seq_along(sizes)))
Idents(obj) <- "cluster"
obj <- RunUMAP(obj, reduction = red, dims = dims, seed.use = params$seed, verbose = FALSE)

cond <- params$condition
um <- Embeddings(obj, "umap")
cells <- data.frame(cell = colnames(obj), sample = obj$sample, group = obj[[cond, drop = TRUE]], cluster = obj$cluster,
                    UMAP_1 = round(um[, 1], 4), UMAP_2 = round(um[, 2], 4))
data.table::fwrite(cells, file.path(out_dir, "cells.csv.gz"))
cps <- as.data.frame.matrix(table(obj$cluster, obj$sample))
write_table(cbind(cluster = rownames(cps), cps), file.path(out_dir, "clusters_per_sample.csv"))

frac_top <- apply(as.matrix(cps), 1, function(r) max(r) / sum(r))
top_sample <- colnames(cps)[apply(as.matrix(cps), 1, which.max)]
flags <- list()
if (length(unique(obj$sample)) > 1) for (k in which(frac_top > 0.8)) {
  flags[[length(flags) + 1]] <- list(cluster = rownames(cps)[k], flag = "one_sample",
                                     message = sprintf("Cluster %s: %.0f%% of its cells come from %s.", rownames(cps)[k], 100 * frac_top[k], top_sample[k]))
}
write_json_file(list(algorithm = params$cluster_algorithm, resolution = params$cluster_resolution, reduction = red, n_pcs = max(dims),
                     n_clusters = length(sizes), cluster_sizes = as.list(setNames(as.integer(sizes), relabel[names(sizes)])),
                     flags = flags), file.path(out_dir, "cluster_summary.json"))

ps <- umap_point_size(ncol(obj), params)
centres <- aggregate(cbind(UMAP_1, UMAP_2) ~ cluster, cells, median)
base <- function(colour_by, title, cols = NULL) {
  p <- ggplot(cells[sample.int(nrow(cells)), ], aes(UMAP_1, UMAP_2, colour = .data[[colour_by]])) + geom_point(size = ps, stroke = 0) +
    theme_codebank(11) + theme(axis.text = element_blank(), axis.ticks = element_blank()) + labs(title = title, colour = NULL) +
    guides(colour = guide_legend(override.aes = list(size = 3)))
  if (!is.null(cols)) p <- p + scale_colour_manual(values = cols)
  p
}
save_plot(base("cluster", sprintf("%d clusters (resolution %g)", length(sizes), params$cluster_resolution), many_colours(length(sizes))) +
            geom_text(data = centres, aes(UMAP_1, UMAP_2, label = cluster), colour = "black", size = 3.5, inherit.aes = FALSE),
          file.path(out_dir, "umap_clusters.png"), width = 7.5, height = 6)
save_plot(base("sample", "Samples", many_colours(length(unique(cells$sample)))), file.path(out_dir, "umap_samples.png"), width = 7.5, height = 6)
grp_levels <- unique(c(params$reference_level, params$test_level, sort(unique(cells$group))))
save_plot(base("group", sprintf("%s (%s vs %s)", cond, params$test_level, params$reference_level), group_palette(grp_levels, params)),
          file.path(out_dir, "umap_condition.png"), width = 7.5, height = 6)

save_sc(obj, run_dir, STEP)
write_step_provenance(run_dir, STEP, started, params_used = params[c("cluster_resolution", "cluster_algorithm", "n_pcs", "seed")],
                      packages = c("Seurat", "uwot"), outputs = list.files(out_dir))
log_info(sprintf("Step SC05 done: %d clusters; %d flagged as one-sample clusters.", length(sizes), length(flags)))
