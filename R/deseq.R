# =============================================================================
# R/deseq.R  --  the code bank's two-group DESeq2 analysis, shared
# =============================================================================
# Used by step 04 of the main pipeline and by the single-cell module's pseudobulk
# step (scrna/scripts/SC09_pseudobulk_de.R), so both test genes the same way:
#   design ~ covariates + condition, reference group as baseline; low-count filter;
#   DESeq() Wald test; BH padj with independent filtering (alpha = padj_cutoff);
#   apeglm (default) / ashr / normal shrinkage for log2FC (p-values unshrunken);
#   significant = padj < padj_cutoff and |shrunken log2FC| > log2fc_cutoff.
# Positive log2FoldChange = higher in test_level than in reference_level.
#
# Source after R/utils.R. Needs DESeq2 (apeglm / ashr when chosen).
# =============================================================================

# counts: integer matrix (genes x samples), colnames = meta$sample_id
# meta:   data.frame with sample_id, the condition column and the covariates
# p:      list with condition, reference_level, test_level, covariates, numeric_covariates,
#         min_count, min_samples, padj_cutoff, log2fc_cutoff, lfc_shrinkage
# Returns list(table, dds, coef_name, level_maps, shrink_requested, shrink_used, fit_type, n_kept)
deseq2_two_group <- function(counts, meta, p) {
  suppressPackageStartupMessages(library(DESeq2))
  cond <- p$condition; ref <- p$reference_level; test <- p$test_level
  covs <- as.character(unlist(p$covariates %||% character(0)))
  numeric_covs <- as.character(unlist(p$numeric_covariates %||% character(0)))

  # ---- Model data with R-safe names --------------------------------------------
  # DESeq2 needs syntactic column and level names. We convert them here and keep
  # a map so that every output uses the original names.
  safe_name <- function(x) make.names(x)
  col_data <- data.frame(row.names = meta$sample_id)
  level_maps <- list()
  for (v in c(covs, cond)) {
    sv <- safe_name(v)
    if (v %in% numeric_covs) {
      col_data[[sv]] <- as.numeric(scale(as.numeric(meta[[v]])))   # centred and scaled
    } else {
      lv <- if (v == cond) levels(condition_factor(meta, p)) else sort(unique(as.character(meta[[v]])))
      map <- setNames(make.names(lv, unique = TRUE), lv)
      level_maps[[v]] <- as.list(map)
      col_data[[sv]] <- factor(unname(map[as.character(meta[[v]])]), levels = unname(map))
    }
  }
  cond_s <- safe_name(cond)
  ref_s <- level_maps[[cond]][[ref]]; test_s <- level_maps[[cond]][[test]]
  col_data[[cond_s]] <- relevel(col_data[[cond_s]], ref = ref_s)
  design <- as.formula(paste("~", paste(c(safe_name(covs), cond_s), collapse = " + ")))

  # ---- Filter and fit ----------------------------------------------------------
  keep <- low_count_filter(counts, p$min_count, p$min_samples)
  log_info(sprintf("Low-count filter (>= %d reads in >= %d samples): %d of %d genes kept.",
                   p$min_count, p$min_samples, sum(keep), length(keep)))
  dds <- DESeqDataSetFromMatrix(countData = counts[keep, , drop = FALSE], colData = col_data, design = design)
  dds <- with_logged_warnings(DESeq(dds, quiet = TRUE))
  fit_type <- attr(dispersionFunction(dds), "fitType") %||% "parametric"

  coef_name <- paste(cond_s, test_s, "vs", ref_s, sep = "_")
  if (!coef_name %in% resultsNames(dds)) {
    fail("Expected coefficient '", coef_name, "' not found among: ", paste(resultsNames(dds), collapse = ", "))
  }
  res <- results(dds, contrast = c(cond_s, test_s, ref_s), alpha = p$padj_cutoff)

  # ---- Fold-change shrinkage ---------------------------------------------------
  shrink_requested <- p$lfc_shrinkage %||% "apeglm"
  shrink_used <- shrink_requested
  lfc_shrunk <- res$log2FoldChange
  lfc_se <- res$lfcSE
  if (shrink_requested != "none") {
    shr <- tryCatch({
      if (shrink_requested == "apeglm") {
        if (!requireNamespace("apeglm", quietly = TRUE)) stop("package 'apeglm' is not installed")
        lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)
      } else if (shrink_requested == "ashr") {
        if (!requireNamespace("ashr", quietly = TRUE)) stop("package 'ashr' is not installed")
        lfcShrink(dds, contrast = c(cond_s, test_s, ref_s), type = "ashr", quiet = TRUE)
      } else if (shrink_requested == "normal") {
        lfcShrink(dds, contrast = c(cond_s, test_s, ref_s), type = "normal", quiet = TRUE)
      } else stop("unknown lfc_shrinkage '", shrink_requested, "'")
    }, error = function(e) e)
    if (inherits(shr, "error")) {
      log_warn("Fold-change shrinkage '", shrink_requested, "' failed (", conditionMessage(shr),
               "). Falling back to 'normal' shrinkage.")
      shr <- lfcShrink(dds, contrast = c(cond_s, test_s, ref_s), type = "normal", quiet = TRUE)
      shrink_used <- "normal"
    }
    stopifnot(identical(rownames(shr), rownames(res)))
    lfc_shrunk <- shr$log2FoldChange
    lfc_se <- shr$lfcSE
  }

  # ---- Results table (without gene annotation) -----------------------------------
  norm <- counts(dds, normalized = TRUE)
  grp_raw <- as.character(meta[[cond]])
  tab <- data.frame(
    gene_id = rownames(res),
    baseMean = res$baseMean,
    log2FoldChange = lfc_shrunk,
    lfcSE = lfc_se,
    log2FoldChange_unshrunken = res$log2FoldChange,
    stat = res$stat,
    pvalue = res$pvalue,
    padj = res$padj,
    stringsAsFactors = FALSE
  )
  tab[[paste0("mean_normalized_", ref)]] <- rowMeans(norm[, grp_raw == ref, drop = FALSE])
  tab[[paste0("mean_normalized_", test)]] <- rowMeans(norm[, grp_raw == test, drop = FALSE])

  sig <- !is.na(tab$padj) & tab$padj < p$padj_cutoff & abs(tab$log2FoldChange) > p$log2fc_cutoff
  tab$significant <- sig
  tab$direction <- ifelse(sig & tab$log2FoldChange > 0, "up",
                          ifelse(sig & tab$log2FoldChange < 0, "down", "not significant"))
  tab$note <- ifelse(is.na(tab$pvalue), "no p-value: flagged as a count outlier (Cook's distance) by DESeq2",
                     ifelse(is.na(tab$padj), "no adjusted p-value: mean count too low (removed by independent filtering)", ""))
  list(table = tab, dds = dds, coef_name = coef_name, level_maps = level_maps, shrink_requested = shrink_requested,
       shrink_used = shrink_used, fit_type = fit_type, n_kept = sum(keep))
}
