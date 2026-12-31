#!/usr/bin/env Rscript
# =============================================================================
# SC15_integration.R  --  integration with other omics measured on the study's samples (or related samples)
# =============================================================================
# A. Bulk RNA-seq deconvolution (bulk_counts_file): the cell-type proportions of each bulk sample, estimated with
#    this study's own cell types as the reference. Signature: for each cell type, the deconv_genes_per_type genes
#    most specific to it (mean expression per cell, counts per 10,000, against the highest other cell type). Each
#    bulk sample's profile is fitted as a non-negative mix of the cell-type profiles (NNLS; Lawson & Hanson), giving
#    mRNA shares, then cell shares (divided by each cell type's RNA per cell). With bulk_metadata_file and a
#    condition column, the groups' proportions are compared (t-test on logit proportions, BH).
#    For bulk samples from the main RNA-seq pipeline: its counts table (gene IDs) is matched through this study's
#    gene IDs.
# B. MOFA2 (Argelaguet et al. 2018/2020) across the study's sample-level layers: pseudobulk expression of each cell
#    type (mofa_genes_per_type most variable genes, log CPM), cell-type composition (centred log-ratio) and any
#    extra_layers (other omics measured on the same samples: lipids, metabolites, proteins, methylation, ...).
#    Finds a few factors shared across layers; reports how much of each layer each factor explains, the features
#    that drive it, and how each factor relates to the groups and covariates. Needs >= 6 samples (mofa: auto) and the
#    scrna Python (mofapy2). Exploratory: with few samples, read factors as hypotheses.
#
# Outputs (in <run_dir>/SC15_integration/): deconvolution_proportions.csv, deconvolution_fit.csv,
# deconvolution_signature.csv, deconvolution_group_test.csv, deconvolution.png; mofa_factors.csv,
# mofa_variance_explained.csv, mofa_top_weights.csv, mofa_factor_associations.csv, mofa_variance.png,
# mofa_factors.png, mofa_model.hdf5; integration_summary.json
# =============================================================================

REPO_ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "scrna/scripts/x"), "..", ".."))
})
source(file.path(REPO_ROOT, "R", "utils.R"))
source(file.path(REPO_ROOT, "scrna", "R", "scrna_utils.R"))
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(ggplot2) })

STEP <- "SC15_integration"
started <- Sys.time()
params <- load_scrna_params(step_args()$run_dir)
run_dir <- params$run_dir
out_dir <- step_dir(run_dir, STEP)
cond <- params$condition; ref <- params$reference_level; test <- params$test_level; covs <- params$covariates
log_info("Step SC15: integration with other omics")
summary <- list(deconvolution = list(run = FALSE), mofa = list(run = FALSE))
want_mofa <- !(identical(params$mofa, "no") || isFALSE(params$mofa))
obj <- load_sc(run_dir, STEP)
md <- obj[[]]
counts <- SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")
cells_ok <- md$cell_type != "unassigned"

# ---- A. bulk deconvolution -------------------------------------------------------------------------------
if (!is.null(params$bulk_counts_file)) {
  if (!file.exists(params$bulk_counts_file)) fail("bulk_counts_file not found: ", params$bulk_counts_file)
  log_info("A. Bulk deconvolution with this study's cell types: ", basename(params$bulk_counts_file))
  B <- read_table_file(params$bulk_counts_file)
  ids <- as.character(B[[1]]); B <- as.matrix(B[, -1, drop = FALSE]); rownames(B) <- ids
  storage.mode(B) <- "numeric"
  # gene names: symbols as in the single-cell data, or gene IDs through SC01's table
  gid <- data.table::fread(file.path(run_dir, "SC01_validate_scrna", "gene_ids.csv"), data.table = FALSE)
  if (mean(rownames(B) %in% rownames(counts)) < 0.3) {
    sym <- gid$gene[match(strip_ensembl_version(rownames(B)), strip_ensembl_version(gid$gene_id))]
    keep <- !is.na(sym)
    B <- B[keep, , drop = FALSE]; rownames(B) <- sym[keep]
    B <- rowsum(B, rownames(B))
  }
  common <- intersect(rownames(B), rownames(counts))
  log_info(sprintf("  %d bulk samples; %d genes shared with the single-cell data", ncol(B), length(common)))
  if (length(common) < 200) fail("Only ", length(common), " genes are shared between the bulk counts and the single-cell data (gene symbols or IDs of the same species?).")
  types <- sort(unique(md$cell_type[cells_ok]))
  tsum <- sum_by_group(counts[common, cells_ok, drop = FALSE], md$cell_type[cells_ok])[, types, drop = FALSE]
  ncell <- as.numeric(table(md$cell_type[cells_ok])[types])
  libsize <- as.numeric(Matrix::colSums(counts[, cells_ok, drop = FALSE]))
  rna_per_cell <- tapply(libsize, md$cell_type[cells_ok], mean)[types]
  prof <- sweep(as.matrix(tsum), 2, as.numeric(Matrix::colSums(sum_by_group(counts[, cells_ok, drop = FALSE], md$cell_type[cells_ok])[, types, drop = FALSE])), "/") * 1e4
  # signature genes: most specific to each type
  sig <- character(0)
  for (t in types) {
    other <- if (length(types) > 1) apply(prof[, setdiff(types, t), drop = FALSE], 1, max) else 0
    sc <- log2(prof[, t] + 1) - log2(other + 1)
    cand <- names(sort(sc[prof[, t] >= 1], decreasing = TRUE))
    sig <- union(sig, head(cand, params$deconv_genes_per_type))
  }
  S <- prof[sig, , drop = FALSE]
  bcp <- sweep(B[common, , drop = FALSE], 2, colSums(B[common, , drop = FALSE]), "/") * 1e4
  rows <- list(); fit <- list()
  for (j in colnames(bcp)) {
    y <- bcp[sig, j]
    nn <- nnls::nnls(S, y)
    w <- pmax(nn$x, 0); names(w) <- types
    mrna <- w / max(sum(w), 1e-12)
    cellf <- (w / rna_per_cell) / sum(w / rna_per_cell)
    recon <- as.numeric(S %*% w)
    rows[[j]] <- data.frame(sample = j, cell_type = types, mrna_share = mrna, cell_share = as.numeric(cellf))
    fit[[j]] <- data.frame(sample = j, r = stats::cor(log1p(y), log1p(recon)), rmse = sqrt(mean((y - recon)^2)), genes = length(sig))
  }
  P <- do.call(rbind, rows); Fq <- do.call(rbind, fit)
  write_table(P, file.path(out_dir, "deconvolution_proportions.csv"))
  write_table(Fq, file.path(out_dir, "deconvolution_fit.csv"))
  write_table(data.frame(gene = rownames(S), S, check.names = FALSE), file.path(out_dir, "deconvolution_signature.csv"))
  flags <- if (any(Fq$r < 0.7)) list(sprintf("Poor fit for %s (r < 0.7): those bulk samples may contain cell types this study lacks.",
                                              paste(Fq$sample[Fq$r < 0.7], collapse = ", "))) else list()
  gt <- NULL
  if (!is.null(params$bulk_metadata_file) && file.exists(params$bulk_metadata_file)) {
    bm <- read_table_file(params$bulk_metadata_file); rownames(bm) <- as.character(bm[[1]])
    bc <- params$bulk_condition %||% cond
    if (bc %in% names(bm)) {
      P$group <- bm[P$sample, bc]
      lv <- unique(stats::na.omit(P$group))
      r0 <- if (ref %in% lv) ref else lv[1]; t0 <- if (test %in% lv) test else setdiff(lv, r0)[1]
      if (!is.na(t0)) {
        lg <- function(p) log((p + 1e-3) / (1 - p + 1e-3))
        gt <- do.call(rbind, lapply(types, function(t) {
          a <- P$cell_share[P$cell_type == t & P$group == t0]; b <- P$cell_share[P$cell_type == t & P$group == r0]
          p <- if (length(a) >= 2 && length(b) >= 2) tryCatch(stats::t.test(lg(a), lg(b))$p.value, error = function(e) NA) else NA
          data.frame(cell_type = t, mean_reference = mean(b), mean_test = mean(a), difference = mean(a) - mean(b), p = p)
        }))
        gt$fdr <- stats::p.adjust(gt$p, "BH"); gt$comparison <- sprintf("%s vs %s", t0, r0)
        write_table(gt, file.path(out_dir, "deconvolution_group_test.csv"))
      }
    }
  }
  p <- ggplot(P, aes(sample, cell_share, fill = cell_type)) + geom_col() + coord_flip() +
    scale_fill_manual(values = many_colours(length(types))) + labs(x = NULL, y = "estimated share of cells", fill = NULL) + theme_codebank()
  save_plot(p, file.path(out_dir, "deconvolution.png"), width = 8, height = 1.5 + 0.3 * ncol(B))
  summary$deconvolution <- list(run = TRUE, method = "NNLS on this study's cell-type profiles (counts per 10,000) over cell-type-specific genes; cell shares corrected for RNA per cell",
                                bulk_samples = ncol(B), genes_shared = length(common), signature_genes = length(sig), median_fit_r = stats::median(Fq$r),
                                group_test = if (!is.null(gt)) gt else NULL, flags = flags)
  for (f in flags) log_warn(f)
  log_info(sprintf("  signature of %d genes; median fit r = %.2f", length(sig), stats::median(Fq$r)))
}

# ---- B. MOFA2 across sample-level layers -------------------------------------------------------------------
samples <- unique(as.character(md$sample))
mofa_why <- NULL
if (!want_mofa) mofa_why <- "mofa: no."
if (is.null(mofa_why) && length(samples) < 6) mofa_why <- sprintf("needs at least 6 samples (this study has %d).", length(samples))
py <- scrna_python(params)
if (is.null(mofa_why) && is.null(py)) mofa_why <- "the scrna Python (mofapy2) is not installed: scrna/install/install_scrna.sh, or set scrna_python."
if (is.null(mofa_why)) {
  log_info("B. MOFA2 across the sample-level layers")
  layers <- list()
  cn <- table(md$cell_type[cells_ok], md$sample[cells_ok])
  for (t in rownames(cn)) {
    if (any(cn[t, samples] < params$pb_min_cells)) next          # a layer needs the cell type in every sample
    pb <- as.matrix(sum_by_group(counts[, cells_ok & md$cell_type == t, drop = FALSE], md$sample[cells_ok & md$cell_type == t]))[, samples, drop = FALSE]
    lcpm <- log2(sweep(pb, 2, colSums(pb), "/") * 1e6 + 1)
    lcpm <- lcpm[rowSums(pb >= 10) >= max(2, length(samples) / 2), , drop = FALSE]
    v <- apply(lcpm, 1, stats::var)
    lcpm <- lcpm[head(order(v, decreasing = TRUE), params$mofa_genes_per_type), , drop = FALSE]
    rownames(lcpm) <- paste0(rownames(lcpm), "|", t)
    layers[[paste0("RNA ", t)]] <- lcpm
  }
  if (nrow(cn) >= 3) {
    prop <- sweep(as.matrix(cn[, samples, drop = FALSE]), 2, colSums(cn[, samples, drop = FALSE]), "/")
    clr <- apply(log(prop + 1e-3), 2, function(x) x - mean(x))
    rownames(clr) <- paste0(rownames(clr), "|share")
    layers[["composition"]] <- clr
  }
  for (f in params$extra_layers) {
    if (!file.exists(f)) fail("extra_layers file not found: ", f)
    X <- read_table_file(f); fn <- as.character(X[[1]]); X <- as.matrix(X[, -1, drop = FALSE]); rownames(X) <- fn
    miss <- setdiff(samples, colnames(X))
    if (length(miss) == length(samples)) fail("extra layer ", basename(f), ": no column named like the samples (", paste(head(samples, 3), collapse = ", "), " ...)")
    X <- X[, intersect(samples, colnames(X)), drop = FALSE]
    full <- matrix(NA_real_, nrow(X), length(samples), dimnames = list(rownames(X), samples)); full[, colnames(X)] <- X
    layers[[tools::file_path_sans_ext(basename(f))]] <- full
    log_info(sprintf("  extra layer %s: %d features, %d of %d samples", basename(f), nrow(X), ncol(X), length(samples)))
  }
  if (length(layers) < 2) {
    mofa_why <- "fewer than two layers (cell types present in every sample, composition, extra layers)."
  } else {
    Sys.setenv(RETICULATE_PYTHON = py)
    suppressPackageStartupMessages(library(MOFA2))
    set.seed(params$seed)
    mo <- create_mofa_from_matrix(lapply(layers, function(x) x[, samples, drop = FALSE]))
    mopts <- get_default_model_options(mo); mopts$num_factors <- min(params$mofa_factors, max(2L, length(samples) %/% 3L))   # about one factor per 3 samples
    dopts <- get_default_data_options(mo); dopts$scale_views <- TRUE
    topts <- get_default_training_options(mo); topts$seed <- params$seed; topts$convergence_mode <- "slow"; topts$verbose <- FALSE
    mo <- prepare_mofa(mo, data_options = dopts, model_options = mopts, training_options = topts)
    outfile <- file.path(out_dir, "mofa_model.hdf5")
    mo <- run_mofa(mo, outfile, use_basilisk = FALSE)
    Z <- get_factors(mo)[[1]]
    ve <- get_variance_explained(mo)$r2_per_factor[[1]]
    Wt <- get_weights(mo, scale = TRUE)
    write_table(data.frame(sample = rownames(Z), Z, check.names = FALSE), file.path(out_dir, "mofa_factors.csv"))
    VE <- data.frame(factor = rownames(ve), ve, check.names = FALSE)
    write_table(VE, file.path(out_dir, "mofa_variance_explained.csv"))
    tw <- do.call(rbind, lapply(names(Wt), function(v) do.call(rbind, lapply(colnames(Wt[[v]]), function(fc) {
      w <- Wt[[v]][, fc]; o <- head(order(abs(w), decreasing = TRUE), 15)
      data.frame(layer = v, factor = fc, feature = sub("\\|.*$", "", rownames(Wt[[v]])[o]), weight = w[o])
    }))))
    write_table(tw, file.path(out_dir, "mofa_top_weights.csv"))
    smd <- unique(md[, c("sample", cond, covs), drop = FALSE]); rownames(smd) <- smd$sample
    assoc <- do.call(rbind, lapply(colnames(Z), function(fc) {
      z <- Z[samples, fc]; g <- smd[samples, cond]
      a <- z[g == test]; b <- z[g == ref]
      p <- if (length(a) >= 2 && length(b) >= 2) tryCatch(stats::t.test(a, b)$p.value, error = function(e) NA) else NA
      data.frame(factor = fc, variable = cond, difference = mean(a) - mean(b),
                 r = suppressWarnings(stats::cor(z, as.numeric(g == test))), p = p)
    }))
    assoc$fdr <- stats::p.adjust(assoc$p, "BH")
    write_table(assoc, file.path(out_dir, "mofa_factor_associations.csv"))
    vel <- reshape(VE, direction = "long", varying = setdiff(names(VE), "factor"), v.names = "r2", timevar = "layer",
                   times = setdiff(names(VE), "factor"), idvar = "factor")
    p1 <- ggplot(vel, aes(layer, factor, fill = r2)) + geom_tile() + geom_text(aes(label = round(r2, 0)), size = 3) +
      scale_fill_gradient(low = "white", high = "#0072B2", name = "% variance") + labs(x = NULL, y = NULL) + theme_codebank() +
      theme(axis.text.x = element_text(angle = 30, hjust = 1))
    save_plot(p1, file.path(out_dir, "mofa_variance.png"), width = 1.5 + 1.1 * length(layers), height = 1.2 + 0.5 * ncol(Z))
    if (ncol(Z) >= 2) {
      zz <- data.frame(Z[samples, 1:2], group = smd[samples, cond], sample = samples); names(zz)[1:2] <- c("F1", "F2")
      p2 <- ggplot(zz, aes(F1, F2, colour = group, label = sample)) + geom_point(size = 3) + ggrepel::geom_text_repel(size = 3) +
        scale_colour_manual(values = group_palette(c(ref, test), params)) + labs(x = "Factor 1", y = "Factor 2", colour = NULL) + theme_codebank()
      save_plot(p2, file.path(out_dir, "mofa_factors.png"), width = 6, height = 5)
    }
    best <- assoc[which.min(assoc$p), ]
    summary$mofa <- list(run = TRUE, method = sprintf("MOFA2 %s (mofapy2), %d factors, layers scaled", as.character(packageVersion("MOFA2")), ncol(Z)),
                         layers = lapply(layers, function(x) list(features = nrow(x))), samples = length(samples),
                         factor_most_related_to_groups = if (nrow(best)) list(factor = best$factor, r = best$r, p = best$p) else NULL,
                         note = "Exploratory: with few samples, read the factors as hypotheses.")
    log_info(sprintf("  %d layers, %d factors; %s relates most to the groups (r = %.2f, p = %.3g)", length(layers), ncol(Z), best$factor, best$r, best$p))
  }
}
if (!is.null(mofa_why)) { summary$mofa <- list(run = FALSE, reason = mofa_why); log_info("MOFA2 not run: ", mofa_why) }
if (is.null(params$bulk_counts_file)) summary$deconvolution <- list(run = FALSE, reason = "no bulk_counts_file.")
write_json_file(summary, file.path(out_dir, "integration_summary.json"))
write_step_provenance(run_dir, STEP, started, params_used = params[intersect(c("bulk_counts_file", "bulk_metadata_file", "bulk_condition",
                      "deconv_genes_per_type", "mofa", "mofa_factors", "mofa_genes_per_type", "extra_layers"), names(params))], outputs = list.files(out_dir))
