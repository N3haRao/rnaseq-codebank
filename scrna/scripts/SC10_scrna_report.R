#!/usr/bin/env Rscript
# =============================================================================
# SC10_scrna_report.R  --  methods text
# =============================================================================
# A methods paragraph written from what the run actually did (resolved parameters,
# package versions and the steps' summaries), for papers and for the site.
#
# Outputs (in <run_dir>/SC10_scrna_report/): methods.md
# =============================================================================

REPO_ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "scrna/scripts/x"), "..", ".."))
})
source(file.path(REPO_ROOT, "R", "utils.R"))
source(file.path(REPO_ROOT, "scrna", "R", "scrna_utils.R"))

STEP <- "SC10_scrna_report"
started <- Sys.time()
params <- load_scrna_params(step_args()$run_dir)
run_dir <- params$run_dir
out_dir <- step_dir(run_dir, STEP)
j <- function(step, file) read_json_file(file.path(run_dir, step, file))
qc <- j("SC02_cell_qc", "qc_summary.json"); db <- j("SC03_doublets", "doublet_summary.json"); nz <- j("SC04_normalise_integrate", "normalise_summary.json")
cl <- j("SC05_clusters", "cluster_summary.json"); mk <- j("SC06_markers", "marker_summary.json"); ct <- j("SC07_cell_types", "cell_type_summary.json")
co <- j("SC08_composition", "composition_summary.json"); pb <- j("SC09_pseudobulk_de", "pseudobulk_summary.json")
v <- function(p) tryCatch(as.character(packageVersion(p)), error = function(e) "?")

txt <- c("# Methods: single-cell RNA-seq", "",
  sprintf(paste("Single-cell RNA-seq data of %d samples (%d cells before QC) were analysed with the code bank's scrna module (version %s) in R %s",
                "with Seurat %s. Cells were filtered %s; %d of %d cells were kept."),
          params$n_samples, params$n_cells_input, CODE_BANK_VERSION, paste(R.version$major, R.version$minor, sep = "."), v("Seurat"),
          qc$rule %||% "", qc$cells_after %||% NA, qc$cells_before %||% NA),
  "",
  if (!is.null(db) && db$method != "none") sprintf("Doublets were identified per sample with %s (%d cells, %.1f%%)%s.", db$method, db$n_doublets,
                                                   100 * (db$doublet_rate %||% 0), if (isTRUE(db$removed)) " and removed" else "; they were kept" ) else "Doublets were not removed.",
  "",
  sprintf(paste("Counts were normalised (%s), %d variable genes were selected (vst) and scaled, and %d principal components were used.",
                "%s Cells were clustered on a shared-nearest-neighbour graph (%s, resolution %g; %d clusters) and embedded with UMAP.",
                "Integration changed only the embedding; differential expression used the raw counts."),
          if (identical(params$normalisation, "sctransform")) "SCTransform v2" else "log-normalisation to 10,000 counts per cell",
          nz$n_variable_genes %||% params$n_variable_genes, nz$n_pcs %||% params$n_pcs,
          if (!identical(nz$integration, "none")) sprintf("Samples were integrated with Harmony %s (%s).", v("harmony"), nz$integration) else "No integration was applied.",
          cl$algorithm %||% "", cl$resolution %||% NA, cl$n_clusters %||% NA),
  "",
  if (!is.null(mk)) sprintf("Marker genes of each cluster were found with Seurat's FindAllMarkers (%s; min.pct %g, log2FC >= %g).", "Wilcoxon rank-sum, one cluster against all other cells",
                            mk$min_pct, mk$min_log2fc) else NULL,
  "",
  sprintf("Cell types were assigned with %s against %s; each cluster was given the label of the majority of its cells (at least %.0f%% of them, otherwise 'mixed'). %d cell types were found.",
          ct$method %||% "no reference", ct$reference %||% "none", 100 * as.numeric(params$annotation_min_fraction), ct$n_cell_types %||% NA),
  "",
  if (isTRUE(co$tested)) sprintf("Differences in cell-type proportions between %s were tested with %s.", co$comparison, co$method) else
    sprintf("Cell-type proportions were not tested (%s)", co$reason %||% "step not run"),
  "",
  if (isTRUE(pb$tested)) sprintf(paste("Differential expression between %s was tested per cell type on pseudobulk profiles: raw counts summed per sample and cell type",
                                       "(samples with at least %d cells of the type; at least %d samples per group), analysed with DESeq2 %s (design %s, Wald test,",
                                       "Benjamini-Hochberg adjusted p-values, apeglm-shrunken log2 fold changes; significant: %s). %d cell types were tested."),
                                 pb$comparison, pb$pb_min_cells, pb$pb_min_samples, v("DESeq2"), pb$design_formula, pb$significance_rule, length(pb$cell_types)) else
    sprintf("Pseudobulk differential expression was not run (%s)", pb$reason %||% "step not run"),
  "", "## Software", "",
  paste0("- ", c("Seurat", "SeuratObject", "scDblFinder", "harmony", "SingleR", "speckle", "DESeq2", "apeglm"), " ",
         vapply(c("Seurat", "SeuratObject", "scDblFinder", "harmony", "SingleR", "speckle", "DESeq2", "apeglm"), v, "")),
  "", "## References", "",
  "- Hao Y et al. (2024) Dictionary learning for integrative, multimodal and scalable single-cell analysis. Nat Biotechnol (Seurat v5).",
  "- Germain P-L et al. (2021) Doublet identification in single-cell sequencing data using scDblFinder. F1000Research.",
  "- Korsunsky I et al. (2019) Fast, sensitive and accurate integration of single-cell data with Harmony. Nat Methods.",
  "- Aran D et al. (2019) Reference-based analysis of lung single-cell sequencing reveals a transitional profibrotic macrophage. Nat Immunol (SingleR).",
  "- Phipson B et al. (2022) propeller: testing for differences in cell type proportions in single cell data. Bioinformatics.",
  "- Love MI, Huber W, Anders S (2014) Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biol.",
  "- Squair JW et al. (2021) Confronting false discoveries in single-cell differential expression. Nat Commun (pseudobulk).")
writeLines(txt[!is.na(txt)], file.path(out_dir, "methods.md"))
write_step_provenance(run_dir, STEP, started, params_used = list(), outputs = list.files(out_dir))
log_info("Step SC10 done: methods.md")
