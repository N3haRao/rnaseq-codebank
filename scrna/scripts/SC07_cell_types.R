#!/usr/bin/env Rscript
# =============================================================================
# SC07_cell_types.R  --  cell types from a reference (SingleR)
# =============================================================================
# Each cell is compared with a labelled reference of purified cell types (celldex,
# through Bioconductor's ExperimentHub, or a reference file) by SingleR: Spearman
# correlation on the reference's marker genes, with fine-tuning. Labels whose score
# is not clearly above the others are pruned ("unassigned").
# A cluster takes the label most of its cells have when at least
# annotation_min_fraction of them have it; otherwise it is "mixed".
# cell_type_level = cluster: every cell takes its cluster's label (the default) |
#                   cell:    each cell keeps its own label.
#
# Cell types are this step's result: the site's assistant may explain them, never assign them itself.
#
# Outputs (in <run_dir>/SC07_cell_types/): cell_types_per_cell.csv.gz, cell_types_per_cluster.csv,
# cell_type_summary.json, umap_cell_types.png, sc.rds
# =============================================================================

REPO_ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "scrna/scripts/x"), "..", ".."))
})
source(file.path(REPO_ROOT, "R", "utils.R"))
source(file.path(REPO_ROOT, "scrna", "R", "scrna_utils.R"))
suppressPackageStartupMessages({ library(Seurat); library(ggplot2) })

STEP <- "SC07_cell_types"
started <- Sys.time()
params <- load_scrna_params(step_args()$run_dir)
run_dir <- params$run_dir
out_dir <- step_dir(run_dir, STEP)
obj <- load_sc(run_dir, STEP)
set.seed(params$seed)

refname <- params$annotation_reference %||% "auto"
if (refname == "auto") refname <- switch(params$organism, human = "hpca", mouse = "mouse_rnaseq", "none")
ref_desc <- NULL
if (refname == "none") {
  log_info("Step SC07: no reference (annotation_reference: none): clusters are named 'cluster <n>'.")
  obj$cell_type_cell <- NA_character_; obj$cell_type_score <- NA_real_
  per_cluster <- data.frame(cluster = levels(obj$cluster), cell_type = paste("cluster", levels(obj$cluster)),
                            fraction = NA_real_, n_cells = as.integer(table(obj$cluster)), second = NA_character_)
} else {
  suppressPackageStartupMessages({ library(SingleR); library(SummarizedExperiment) })
  if (refname == "file") {
    f <- resolve_path(params$annotation_reference_file)
    if (is.null(f) || !file.exists(f)) fail("annotation_reference_file was not found: ", params$annotation_reference_file %||% "(empty)")
    ref <- readRDS(f)
    lab_col <- params$annotation_label_column %||% "label"
    if (!lab_col %in% names(colData(ref))) fail("The reference file has no colData column '", lab_col, "' (columns: ", paste(names(colData(ref)), collapse = ", "), ").")
    labels <- as.character(ref[[lab_col]])
    ref_desc <- sprintf("reference file %s (labels: %s)", basename(f), lab_col)
  } else {
    if (!is.null(CELLDEX_REFS[[refname]]) && CELLDEX_REFS[[refname]]$organism != params$organism && params$organism %in% c("human", "mouse"))
      log_warn(sprintf("The %s reference is %s, the data look %s.", CELLDEX_REFS[[refname]]$title, CELLDEX_REFS[[refname]]$organism, params$organism))
    log_info("Downloading / reading the ", CELLDEX_REFS[[refname]]$title, " reference (celldex, ExperimentHub)")
    ref <- load_celldex(refname)
    labels <- as.character(ref[[if (params$annotation_label == "fine") "label.fine" else "label.main"]])
    ref_desc <- sprintf("%s (celldex 1.0.0, %s labels)", CELLDEX_REFS[[refname]]$title, params$annotation_label)
  }
  if (!"logcounts" %in% assayNames(ref)) fail("The reference has no 'logcounts' assay.")
  data <- SeuratObject::LayerData(obj, assay = if ("RNA" %in% SeuratObject::Assays(obj)) "RNA" else SeuratObject::DefaultAssay(obj), layer = "data")
  common <- intersect(rownames(data), rownames(ref))
  log_info(sprintf("Step SC07: SingleR %s, %s; %d genes shared with the data", as.character(packageVersion("SingleR")), ref_desc, length(common)))
  if (length(common) < 500) fail(sprintf("Only %d genes are shared with the reference: are the genes named by symbol, and is it the right organism?", length(common)))
  pred <- SingleR(test = data[common, ], ref = ref[common, ], labels = labels, de.method = "classic")
  lab <- ifelse(is.na(pred$pruned.labels), "unassigned", pred$pruned.labels)
  obj$cell_type_cell <- lab
  obj$cell_type_score <- apply(pred$scores, 1, max)
  per_cluster <- do.call(rbind, lapply(levels(obj$cluster), function(k) {
    v <- obj$cell_type_cell[obj$cluster == k]
    t <- sort(table(v[v != "unassigned"]), decreasing = TRUE)
    top <- if (length(t)) names(t)[1] else "unassigned"
    fr <- if (length(t)) as.numeric(t[1]) / length(v) else 0
    data.frame(cluster = k, cell_type = if (fr >= params$annotation_min_fraction) top else paste0("mixed (", top, ")"),
               fraction = round(fr, 3), n_cells = length(v), second = if (length(t) > 1) names(t)[2] else NA_character_)
  }))
  data.table::fwrite(data.frame(cell = colnames(obj), cluster = obj$cluster, label = pred$labels, pruned_label = lab,
                                score = round(obj$cell_type_score, 4), delta = round(pred$delta.next, 4)),
                     file.path(out_dir, "cell_types_per_cell.csv.gz"))
}
obj$cell_type_cluster <- per_cluster$cell_type[match(as.character(obj$cluster), per_cluster$cluster)]
obj$cell_type <- if (params$cell_type_level == "cell" && refname != "none") obj$cell_type_cell else obj$cell_type_cluster
write_table(per_cluster, file.path(out_dir, "cell_types_per_cluster.csv"))

types <- sort(table(obj$cell_type), decreasing = TRUE)
write_json_file(list(method = if (refname == "none") "none" else sprintf("SingleR %s (Spearman, classic marker genes, pruned labels)", as.character(packageVersion("SingleR"))),
                     reference = ref_desc %||% "none", level = params$cell_type_level, min_fraction = params$annotation_min_fraction,
                     n_cell_types = length(types), cells_per_type = as.list(setNames(as.integer(types), names(types))),
                     unassigned_cells_fraction = if (refname == "none") NA else round(mean(obj$cell_type_cell == "unassigned"), 4),
                     mixed_clusters = per_cluster$cluster[startsWith(per_cluster$cell_type, "mixed")],
                     clusters = lapply(seq_len(nrow(per_cluster)), function(i) as.list(per_cluster[i, ]))),
                file.path(out_dir, "cell_type_summary.json"))

um <- Embeddings(obj, "umap")
d <- data.frame(UMAP_1 = um[, 1], UMAP_2 = um[, 2], cell_type = obj$cell_type)
lev <- names(types)
d$cell_type <- factor(d$cell_type, levels = lev)
centres <- aggregate(cbind(UMAP_1, UMAP_2) ~ cell_type, d, median)
p <- ggplot(d[sample.int(nrow(d)), ], aes(UMAP_1, UMAP_2, colour = cell_type)) + geom_point(size = umap_point_size(nrow(d), params), stroke = 0) +
  scale_colour_manual(values = setNames(many_colours(length(lev)), lev)) +
  geom_text(data = centres, aes(UMAP_1, UMAP_2, label = cell_type), colour = "black", size = 3, inherit.aes = FALSE, check_overlap = TRUE) +
  theme_codebank(11) + theme(axis.text = element_blank(), axis.ticks = element_blank()) +
  guides(colour = guide_legend(override.aes = list(size = 3))) + labs(colour = NULL, title = sprintf("Cell types (%s)", ref_desc %||% "no reference"))
save_plot(p, file.path(out_dir, "umap_cell_types.png"), width = 8.5, height = 6)

save_sc(obj, run_dir, STEP)
write_step_provenance(run_dir, STEP, started, params_used = params[c("annotation_reference", "annotation_reference_file", "annotation_label",
                                                                     "annotation_min_fraction", "cell_type_level")],
                      packages = c("Seurat", "SingleR", "ExperimentHub"), outputs = list.files(out_dir))
log_info(sprintf("Step SC07 done: %d cell types over %d clusters.", length(types), nrow(per_cluster)))
