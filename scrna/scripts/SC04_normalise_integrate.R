#!/usr/bin/env Rscript
# =============================================================================
# SC04_normalise_integrate.R  --  normalise, variable genes, PCA, Harmony
# =============================================================================
#   normalisation = lognormalize: counts per 10,000 per cell, log1p (Seurat NormalizeData)
#                 = sctransform:  regularised negative binomial (SCTransform v2)
#   n_variable_genes variable genes (vst), scaled, PCA (50 components; n_pcs used later)
#   integration   = harmony across integration_by (default: samples) when there is more than one,
#                   so the same cell type from different samples / groups clusters together.
# Integration changes only the embedding (PCA -> harmony) used for clusters and UMAP.
# The counts are never changed: pseudobulk DE (SC09) sums the raw counts.
#
# Outputs (in <run_dir>/SC04_normalise_integrate/): variable_genes.csv, pca_elbow.png,
# normalise_summary.json, sc.rds
# =============================================================================

REPO_ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "scrna/scripts/x"), "..", ".."))
})
source(file.path(REPO_ROOT, "R", "utils.R"))
source(file.path(REPO_ROOT, "scrna", "R", "scrna_utils.R"))
suppressPackageStartupMessages({ library(Seurat); library(ggplot2) })

STEP <- "SC04_normalise_integrate"
started <- Sys.time()
params <- load_scrna_params(step_args()$run_dir)
run_dir <- params$run_dir
out_dir <- step_dir(run_dir, STEP)
obj <- load_sc(run_dir, STEP)
set.seed(params$seed)
n_pcs <- as.integer(params$n_pcs)
log_info(sprintf("Step SC04: %s, %d variable genes, PCA on %d cells", params$normalisation, params$n_variable_genes, ncol(obj)))

if (params$normalisation == "sctransform") {
  obj <- with_logged_warnings(SCTransform(obj, vst.flavor = "v2", variable.features.n = params$n_variable_genes, verbose = FALSE, seed.use = params$seed))
  DefaultAssay(obj) <- "SCT"
} else if (params$normalisation == "lognormalize") {
  obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = params$n_variable_genes, verbose = FALSE)
  obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
} else fail("normalisation must be lognormalize or sctransform, not '", params$normalisation, "'.")
npc_fit <- min(50, ncol(obj) - 1, length(VariableFeatures(obj)) - 1)
if (n_pcs > npc_fit) { log_warn(sprintf("n_pcs %d is more than the %d components that can be fitted; using %d.", n_pcs, npc_fit, npc_fit)); n_pcs <- npc_fit }
obj <- RunPCA(obj, npcs = npc_fit, verbose = FALSE, seed.use = params$seed)
sdev <- obj[["pca"]]@stdev
var_expl <- round(100 * sdev^2 / sum(sdev^2), 2)
write_table(data.frame(PC = paste0("PC", seq_along(var_expl)), percent_variance = var_expl, used = seq_along(var_expl) <= n_pcs),
            file.path(out_dir, "pca_variance.csv"))

by <- params$integration_by %||% "sample"
n_batches <- if (by %in% names(obj[[]])) length(unique(obj[[by, drop = TRUE]])) else 0
use_harmony <- switch(params$integration, harmony = TRUE, none = FALSE, auto = n_batches > 1,
                      fail("integration must be auto, harmony or none."))
if (use_harmony && !by %in% names(obj[[]])) fail("integration_by '", by, "' is not a cell-metadata column (", paste(names(obj[[]]), collapse = ", "), ").")
if (use_harmony && n_batches < 2) { log_warn("Only one ", by, ": no integration."); use_harmony <- FALSE }
reduction <- "pca"
if (use_harmony) {
  suppressPackageStartupMessages(library(harmony))
  log_info(sprintf("Harmony %s across %d values of '%s'", as.character(packageVersion("harmony")), n_batches, by))
  obj <- with_logged_warnings(RunHarmony(obj, group.by.vars = by, reduction.use = "pca", dims.use = seq_len(n_pcs),
                                         reduction.save = "harmony", verbose = FALSE))
  reduction <- "harmony"
}
obj@misc$scrna <- list(reduction = reduction, n_pcs = n_pcs, assay = DefaultAssay(obj))

hv <- VariableFeatures(obj)
write_table(data.frame(rank = seq_along(hv), gene = hv), file.path(out_dir, "variable_genes.csv"))
p <- ggplot(data.frame(pc = seq_along(var_expl), v = var_expl), aes(pc, v)) + geom_point() + geom_line() +
  geom_vline(xintercept = n_pcs, linetype = 2, colour = "#D55E00") + theme_codebank(11) +
  labs(x = "principal component", y = "% variance (of the computed components)", title = sprintf("PCA: %d components used (dashed)", n_pcs))
save_plot(p, file.path(out_dir, "pca_elbow.png"), width = 6.5, height = 4.5)
write_json_file(list(normalisation = params$normalisation, n_variable_genes = length(hv), top_variable_genes = head(hv, 20),
                     n_pcs = n_pcs, variance_explained_pct = head(var_expl, n_pcs),
                     integration = if (use_harmony) sprintf("Harmony across %s (%d)", by, n_batches) else "none",
                     reduction_for_clusters = reduction), file.path(out_dir, "normalise_summary.json"))
save_sc(obj, run_dir, STEP)
write_step_provenance(run_dir, STEP, started, params_used = params[c("normalisation", "n_variable_genes", "n_pcs", "integration", "integration_by", "seed")],
                      packages = c("Seurat", if (use_harmony) "harmony", if (params$normalisation == "sctransform") c("sctransform", "glmGamPoi")),
                      outputs = list.files(out_dir))
log_info("Step SC04 done: reduction for clusters = ", reduction, ".")
