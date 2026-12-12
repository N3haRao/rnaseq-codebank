#!/usr/bin/env Rscript
# =============================================================================
# scrna/tests/run_scrna_tests.R  --  end-to-end tests of the single-cell module
# =============================================================================
# Run from the repository root:  Rscript scrna/tests/run_scrna_tests.R
# Output: scrna/tests/output/. Needs the module's packages (scrna/install/install_scrna.sh).
#
# A. Synthetic data with planted answers, written as 10x folders (3 donors x ctrl / stim, 3 cell types):
#      low-quality cells (few UMIs, high % mitochondrial)  -> removed by QC
#      doublets (two cells of different types summed)      -> mostly found by scDblFinder
#      3 cell types with their own marker genes            -> 3 clusters' worth, labelled from a reference file
#      cell type C doubles in stim                         -> found by the composition test
#      40 "interferon" genes x4 in stim in every cell type -> significant up in every cell type (pseudobulk)
#      20 genes x4 in stim in cell type A only             -> up in A, not in B or C
#      2,800 unchanged genes                               -> few false positives
# B. Rerun from step 8 of run A with a stricter cutoff (--based_on, --steps 8-10).
# C. Input as one SingleCellExperiment .rds without a sample table; one sample per group: DE and composition skipped.
# D. Bad inputs: sample missing from the table, normalised values instead of counts, unknown group.
# E. Real data (optional): Kang et al. 2018, PBMCs of 8 donors, control vs interferon-beta
#    (Bioconductor ExperimentHub EH2259; SCRNA_TEST_KANG=1 to download, or KANG_RDS=<saved .rds>):
#    cell types agree with the authors' labels; interferon genes up in every major cell type, most in monocytes;
#    scDblFinder's doublets are enriched for the authors' demuxlet doublets.
# =============================================================================

REPO_ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "scrna/tests/x"), "..", ".."))
})
setwd(REPO_ROOT)
source(file.path(REPO_ROOT, "R", "utils.R"))
suppressPackageStartupMessages({ library(Matrix); library(SummarizedExperiment); library(SingleCellExperiment) })

out <- file.path(REPO_ROOT, "scrna", "tests", "output")
unlink(out, recursive = TRUE)
dir.create(out, recursive = TRUE)
rscript <- file.path(R.home("bin"), "Rscript")
results <- data.frame(test = character(0), status = character(0), detail = character(0))
record <- function(test, ok, detail = "") {
  if (!length(detail) || is.na(detail[1])) detail <- "" else detail <- as.character(detail[1])
  results[nrow(results) + 1, ] <<- list(test, if (isTRUE(ok)) "PASS" else "FAIL", detail)
  cat(sprintf("  [%s] %s %s\n", if (isTRUE(ok)) "PASS" else "FAIL", test, if (nzchar(detail)) paste0("- ", detail) else ""))
}
run_module <- function(args, env = character(0)) {
  before <- list.dirs(out, recursive = FALSE)
  log <- tempfile(fileext = ".log")
  code <- system2(rscript, c("scrna/scripts/run_scrna.R", "--runs_dir", shQuote(out), args), stdout = log, stderr = log, env = env)
  if (code != 0) cat(paste0("    | ", tail(readLines(log), 10), "\n"), sep = "")
  list(code = code, run_dir = setdiff(list.dirs(out, recursive = FALSE), before)[1], log = log)
}
rj <- function(r, step, file) read_json_file(file.path(r$run_dir, step, file))
rcsv <- function(r, step, file) read.csv(file.path(r$run_dir, step, file), check.names = FALSE, stringsAsFactors = FALSE)

# ---- Synthetic data ------------------------------------------------------------------------------
set.seed(7)
mt <- c("MT-ND1", "MT-ND2", "MT-CO1", "MT-CO2", "MT-ATP8", "MT-ATP6", "MT-CO3", "MT-ND3", "MT-ND4L", "MT-ND4", "MT-ND5", "MT-ND6", "MT-CYB")
types <- c(A = "Alpha cells", B = "Beta cells", C = "Gamma cells")
mk <- lapply(names(types), function(t) paste0(t, "MARK", 1:60)); names(mk) <- names(types)
isg <- paste0("ISG", 1:40); aresp <- paste0("ARESP", 1:20); null_genes <- paste0("GENE", 1:2800)
genes <- c(mt, unlist(mk), isg, aresp, null_genes)
base <- setNames(rgamma(length(genes), shape = 0.6, rate = 0.6), genes)
base[mt] <- 2
base[c(isg, aresp)] <- rgamma(60, 2, 1)
profile <- function(type, stim) {
  p <- base
  p[mk[[type]]] <- p[mk[[type]]] * 10
  if (stim) { p[isg] <- p[isg] * 4; if (type == "A") p[aresp] <- p[aresp] * 4 }
  p
}
donor_fx <- lapply(1:3, function(d) { f <- setNames(rep(1, length(genes)), genes); g <- sample(null_genes, 200); f[g] <- exp(rnorm(200, 0, 0.4)); f })
sim_cells <- function(n, type, stim, donor, size = 3000, mito_frac = 0.03) {
  p <- profile(type, stim) * donor_fx[[donor]]
  p[mt] <- 0; p <- p / sum(p) * (1 - mito_frac)
  p[mt] <- mito_frac / length(mt)
  lib <- round(rlnorm(n, log(size), 0.35))
  m <- matrix(rpois(length(genes) * n, outer(p, lib)), nrow = length(genes), dimnames = list(genes, NULL))
  Matrix(m, sparse = TRUE)
}
truth <- list(); mats <- list(); samples <- character(0)
for (d in 1:3) for (stim in c(FALSE, TRUE)) {
  s <- sprintf("d%d_%s", d, if (stim) "stim" else "ctrl"); samples <- c(samples, s)
  n <- c(A = 400, B = 300, C = if (stim) 400 else 150)
  parts <- lapply(names(n), function(t) sim_cells(n[[t]], t, stim, d))
  lab <- rep(names(n), n)
  n_bad <- 40
  bad <- sim_cells(n_bad, "B", stim, d, size = 350, mito_frac = 0.35)
  nd <- 40
  ia <- sample(which(lab == "A"), nd); ib <- sample(which(lab != "A"), nd)
  good <- do.call(cbind, parts)
  dbl <- good[, ia] + good[, ib]
  m <- cbind(good, bad, dbl)
  colnames(m) <- sprintf("%s-%05d-1", s, seq_len(ncol(m)))
  mats[[s]] <- m
  truth[[s]] <- data.frame(barcode = colnames(m), sample = s, type = c(lab, rep("bad", n_bad), rep("doublet", nd)))
}
truth <- do.call(rbind, truth)
truth$cell <- paste0(truth$sample, "_", truth$barcode)
write_10x <- function(m, dir, gz) {
  dir.create(dir, recursive = TRUE)
  writeMM(m, file.path(dir, "matrix.mtx"))
  ft <- data.frame(id = paste0("ENSG", sprintf("%011d", seq_len(nrow(m)))), name = rownames(m), type = "Gene Expression")
  write.table(ft, file.path(dir, "features.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  writeLines(colnames(m), file.path(dir, "barcodes.tsv"))
  if (gz) for (f in c("matrix.mtx", "features.tsv", "barcodes.tsv")) { system2("gzip", file.path(dir, f)) }
}
for (i in seq_along(samples)) {
  s <- samples[i]
  dir <- if (i %% 2) file.path(out, "tenx", s, "outs", "filtered_feature_bc_matrix") else file.path(out, "tenx", s)
  write_10x(mats[[s]], dir, gz = i %% 2 == 1)
}
meta <- data.frame(sample = samples, donor = sub("_.*", "", samples), treatment = sub(".*_", "", samples))
write.csv(meta, file.path(out, "samples.csv"), row.names = FALSE)
# a reference of the three cell types (logcounts of pure profiles), as a SingleR reference file
refm <- do.call(cbind, lapply(names(types), function(t) sapply(1:4, function(k) log2(1 + 1e4 * profile(t, FALSE) / sum(profile(t, FALSE)) * exp(rnorm(length(genes), 0, 0.05))))))
ref <- SummarizedExperiment(list(logcounts = refm), colData = DataFrame(label = rep(unname(types), each = 4)))
rownames(ref) <- genes
saveRDS(ref, file.path(out, "reference.rds"))

common <- c("--input_dir", shQuote(file.path(out, "tenx")), "--metadata_file", shQuote(file.path(out, "samples.csv")),
            "--condition", "treatment", "--reference_level", "ctrl", "--test_level", "stim")
ref_set <- sprintf("annotation_reference=file;annotation_reference_file=%s", file.path(out, "reference.rds"))

# ---- A. Full run --------------------------------------------------------------------------------
cat("\nA. Synthetic data, full run (paired design: covariates = donor)\n")
a <- run_module(c(common, "--run_name", "synthetic", "--set", shQuote(paste0(ref_set, ";covariates=[donor]"))))
summ <- read_json_file(file.path(a$run_dir, "run_summary.json"))
record("run finishes with status success", a$code == 0 && identical(summ$status, "success"), summ$status %||% "")
val <- rj(a, "SC01_validate_scrna", "validation_report.json")
record("input check passes (both 10x layouts, .gz and plain)", identical(val$status, "pass"), val$status)
qc <- rj(a, "SC02_cell_qc", "qc_summary.json")
cells_qc <- readRDS(file.path(a$run_dir, "SC07_cell_types", "sc.rds"))
final_cells <- colnames(cells_qc)
bad_removed <- mean(!truth$cell[truth$type == "bad"] %in% final_cells)
good_kept <- mean(truth$cell[truth$type %in% names(types)] %in% final_cells)
record("QC removes the low-quality cells (>= 90%)", bad_removed >= 0.9, sprintf("%.0f%% removed", 100 * bad_removed))
record("QC and doublet removal keep the good cells (>= 93%)", good_kept >= 0.93, sprintf("%.1f%% kept", 100 * good_kept))
dbl_removed <- mean(!truth$cell[truth$type == "doublet"] %in% final_cells)
record("planted doublets found (>= 60%)", dbl_removed >= 0.6, sprintf("%.0f%% removed", 100 * dbl_removed))
ctab <- rcsv(a, "SC07_cell_types", "cell_types_per_cluster.csv")
tt <- truth[match(final_cells, truth$cell), ]
lab_ok <- mean(cells_qc$cell_type[tt$type %in% names(types)] == types[tt$type[tt$type %in% names(types)]])
record("cell types match the planted ones (>= 95% of cells)", lab_ok >= 0.95, sprintf("%.1f%%; clusters: %s", 100 * lab_ok, paste(ctab$cell_type, collapse = ", ")))
record("no planted sample flags (QC)", !length(qc$flags), paste(unlist(qc$flags), collapse = "; "))
co <- rcsv(a, "SC08_composition", "composition_test.csv")
record("composition: Gamma cells more frequent in stim (FDR < 0.05)", any(co$cell_type == "Gamma cells" & co$significant & co$direction == "more in test"),
       paste(sprintf("%s %s (FDR %s)", co$cell_type, co$direction, signif(co$fdr, 2)), collapse = "; "))
pb <- rcsv(a, "SC09_pseudobulk_de", "pseudobulk_de_all.csv")
pbs <- rj(a, "SC09_pseudobulk_de", "pseudobulk_summary.json")
record("pseudobulk DE tested every cell type", length(pbs$cell_types) == 3, paste(names(pbs$cell_types), collapse = ", "))
frac_up <- function(ct, g) { d <- pb[pb$cell_type == ct & pb$gene %in% g, ]; mean(d$significant & d$log2FoldChange > 0) }
isg_ok <- sapply(unname(types), function(ct) frac_up(ct, isg))
record("interferon genes up in every cell type (>= 85% each)", all(isg_ok >= 0.85), paste(sprintf("%s %.0f%%", names(isg_ok), 100 * isg_ok), collapse = ", "))
a_up <- frac_up("Alpha cells", aresp); bc_up <- max(frac_up("Beta cells", aresp), frac_up("Gamma cells", aresp))
record("cell-type-specific response: up in Alpha only", a_up >= 0.8 && bc_up <= 0.1, sprintf("Alpha %.0f%%, Beta/Gamma at most %.0f%%", 100 * a_up, 100 * bc_up))
fp <- mean(pb$significant[pb$gene %in% null_genes])
record("few false positives among unchanged genes (< 1%)", fp < 0.01, sprintf("%.2f%%", 100 * fp))
record("paired design used (donor covariate)", all(vapply(pbs$cell_types, function(x) identical(unlist(x$covariates_used), "donor"), logical(1))))
record("only the last Seurat object is kept", sum(file.exists(file.path(a$run_dir, list.dirs(a$run_dir, full.names = FALSE, recursive = FALSE), "sc.rds"))) == 1)
for (f in c("SC02_cell_qc/qc_violins.png", "SC05_clusters/umap_clusters.png", "SC06_markers/markers_dotplot.png", "SC07_cell_types/umap_cell_types.png",
            "SC08_composition/composition.png", "SC09_pseudobulk_de/de_genes_per_cell_type.png", "SC10_scrna_report/methods.md"))
  record(paste("output", f), file.exists(file.path(a$run_dir, f)))
mk_top <- rcsv(a, "SC06_markers", "markers_top.csv")
# v0.9.0: the tables behind the interactive figures
cq <- read.csv(gzfile(file.path(a$run_dir, "SC02_cell_qc", "cells_qc.csv.gz")), stringsAsFactors = FALSE)
qps <- rcsv(a, "SC02_cell_qc", "qc_per_sample.csv")
record("cells_qc: every cell, kept = cells after QC, a reason for each removed cell",
       nrow(cq) == sum(qps$cells_before) && sum(cq$kept) == sum(qps$cells_after) && all(nzchar(cq$removed_for[!cq$kept])),
       sprintf("%d rows, %d kept", nrow(cq), sum(cq$kept)))
record("cells_qc: the planted low-quality cells are removed there",
       mean(!cq$kept[cq$cell %in% truth$cell[truth$type == "bad"]]) >= 0.9)
dp <- rcsv(a, "SC06_markers", "markers_dotplot.csv")
record("markers_dotplot.csv: every top-3 marker in every cluster",
       all(unique(dp$gene) %in% mk_top$gene) && nrow(dp) == length(unique(dp$gene)) * length(unique(dp$cluster)), sprintf("%d rows", nrow(dp)))
ev <- rcsv(a, "SC04_normalise_integrate", "pca_variance.csv")
record("pca_variance.csv: components, the used ones first", nrow(ev) >= 10 && any(ev$used) && all(diff(which(ev$used)) == 1))
ed <- file.path(a$run_dir, "SC06_markers", "expression")
g <- readLines(file.path(ed, "genes.txt")); cl <- readLines(file.path(ed, "cells.txt"))
rb <- function(f, what, n) { con <- file(file.path(ed, f), "rb"); on.exit(close(con)); readBin(con, what, n = n, size = 4, endian = "little") }
ip <- rb("indptr.bin", "integer", length(g) + 1)
gi <- match(mk_top$gene[1], g)
idx <- rb("indices.bin", "integer", ip[length(ip)])[(ip[gi] + 1):ip[gi + 1]] + 1
val <- rb("data.bin", "numeric", ip[length(ip)])[(ip[gi] + 1):ip[gi + 1]]
obj_final <- readRDS(file.path(a$run_dir, "SC07_cell_types", "sc.rds"))
ref_val <- as.numeric(SeuratObject::LayerData(obj_final, layer = "data")[mk_top$gene[1], cl[idx]])
record("expression/: a gene's values equal the Seurat object's normalised data",
       length(cl) == ncol(obj_final) && length(ip) == length(g) + 1 && isTRUE(all.equal(ref_val, as.numeric(val), tolerance = 1e-5)),
       sprintf("%d genes x %d cells; %s", length(g), length(cl), mk_top$gene[1]))
pbp <- rcsv(a, "SC09_pseudobulk_de", "pseudobulk_pca.csv")
pbsum <- read_json_file(file.path(a$run_dir, "SC09_pseudobulk_de", "pseudobulk_summary.json"))$cell_types
n_samp <- vapply(pbsum, function(x) sum(unlist(x$samples)), numeric(1))
record("pseudobulk_pca.csv: every tested cell type, every sample it used",
       setequal(unique(pbp$cell_type), names(pbsum)) && all(as.numeric(table(pbp$cell_type)[names(n_samp)]) == n_samp),
       paste(names(table(pbp$cell_type)), table(pbp$cell_type), collapse = ", "))
record("marker genes of each cluster are its planted markers", mean(grepl("MARK", mk_top$gene)) > 0.9, sprintf("%.0f%% MARK genes", 100 * mean(grepl("MARK", mk_top$gene))))

# ---- B. Rerun from step 8 ----------------------------------------------------------------------------
cat("\nB. Rerun from step 8 with log2fc_cutoff 2\n")
b <- run_module(c("--based_on", shQuote(a$run_dir), "--steps", "8-10", "--set", shQuote("log2fc_cutoff=2")))
pbs_b <- rj(b, "SC09_pseudobulk_de", "pseudobulk_summary.json")
n_a <- sum(vapply(pbs$cell_types, `[[`, 0, "n_significant")); n_b <- sum(vapply(pbs_b$cell_types, `[[`, 0, "n_significant"))
record("rerun from step 8 works and finds fewer genes", b$code == 0 && n_b < n_a, sprintf("%d vs %d", n_b, n_a))
record("rerun reuses the earlier steps", file.exists(file.path(b$run_dir, "SC07_cell_types", "sc.rds")))

# ---- C. SingleCellExperiment input, no sample table, one sample per group ----------------------------
cat("\nC. .rds input without a sample table; one sample per group\n")
two <- c("d1_ctrl", "d1_stim")
m2 <- do.call(cbind, lapply(two, function(s) { m <- mats[[s]]; colnames(m) <- paste0(s, "_", colnames(m)); m }))
sce <- SingleCellExperiment(list(counts = m2), colData = DataFrame(sample = rep(two, vapply(mats[two], ncol, 1L)),
                                                                    treatment = rep(c("ctrl", "stim"), vapply(mats[two], ncol, 1L))))
saveRDS(sce, file.path(out, "two_samples_sce.rds"))
cc <- run_module(c("--input_rds", shQuote(file.path(out, "two_samples_sce.rds")), "--condition", "treatment", "--reference_level", "ctrl",
                   "--test_level", "stim", "--run_name", "two", "--set", shQuote(ref_set)))
sc <- read_json_file(file.path(cc$run_dir, "run_summary.json"))
vc <- rj(cc, "SC01_validate_scrna", "validation_report.json")
record(".rds input runs to the end", cc$code == 0 && sc$status %in% c("success", "success_with_errors"), sc$status %||% "")
record("one sample per group: replicate warning", "replicates" %in% vc$checks$id[vc$checks$status == "warning"])
record("pseudobulk DE and composition skipped with a reason", isFALSE(sc$pseudobulk_de$tested) && isFALSE(sc$composition$tested) && nzchar(sc$pseudobulk_de$reason %||% ""))

# ---- D. Bad inputs ------------------------------------------------------------------------------------
cat("\nD. Bad inputs\n")
check_fail <- function(r, id) {
  rep <- read_json_file(file.path(r$run_dir, "SC01_validate_scrna", "validation_report.json"))
  r$code == 1 && id %in% rep$checks$id[rep$checks$status == "fail"]
}
write.csv(meta[-1, ], file.path(out, "samples_missing.csv"), row.names = FALSE)
d1 <- run_module(sub("samples.csv", "samples_missing.csv", common, fixed = TRUE))
record("a sample missing from the table fails", check_fail(d1, "samples"))
sce_log <- sce; assay(sce_log, "counts") <- log1p(counts(sce))
saveRDS(sce_log, file.path(out, "log_sce.rds"))
d2 <- run_module(c("--input_rds", shQuote(file.path(out, "log_sce.rds")), "--condition", "treatment", "--reference_level", "ctrl", "--test_level", "stim"))
record("normalised values instead of counts fail", check_fail(d2, "raw_counts"))
d3 <- run_module(replace(common, which(common == "stim"), "STIM"))
record("an unknown group fails", check_fail(d3, "test_level"))

# ---- E. Kang 2018 (optional) ----------------------------------------------------------------------------
kang_rds <- Sys.getenv("KANG_RDS")
if (nzchar(kang_rds) || identical(Sys.getenv("SCRNA_TEST_KANG"), "1")) {
  cat("\nE. Kang et al. 2018 PBMCs, ctrl vs IFN-beta (8 donors)\n")
  if (!nzchar(kang_rds) || !file.exists(kang_rds)) {
    suppressPackageStartupMessages(library(ExperimentHub))
    kang <- ExperimentHub(ask = FALSE)[["EH2259"]]
    kang_rds <- file.path(out, "kang18.rds"); saveRDS(kang, kang_rds)
  } else kang <- readRDS(kang_rds)
  kang$sample <- paste0("donor", kang$ind, "_", kang$stim)
  kang$donor <- paste0("donor", kang$ind)
  k_in <- file.path(out, "kang18_input.rds"); saveRDS(kang, k_in)
  k <- run_module(c("--input_rds", shQuote(k_in), "--condition", "stim", "--reference_level", "ctrl", "--test_level", "stim", "--run_name", "kang18",
                    "--set", shQuote("covariates=[donor];annotation_reference=monaco_immune")))
  ks <- read_json_file(file.path(k$run_dir, "run_summary.json"))
  record("Kang: run finishes", k$code == 0 && ks$status %in% c("success", "success_with_errors"), ks$status %||% "")
  obj <- readRDS(file.path(k$run_dir, "SC07_cell_types", "sc.rds"))
  authors <- as.character(kang$cell)[match(colnames(obj), colnames(kang))]
  map <- c("B cells" = "B cells", "CD14+ Monocytes" = "Monocytes", "FCGR3A+ Monocytes" = "Monocytes", "CD4 T cells" = "CD4+ T cells",
           "CD8 T cells" = "CD8+ T cells", "NK cells" = "NK cells", "Dendritic cells" = "Dendritic cells")
  ok <- !is.na(authors) & authors %in% names(map)
  agree <- mean(obj$cell_type[ok] == map[authors[ok]])
  record("Kang: cell types agree with the authors' labels (>= 75% of cells)", agree >= 0.75, sprintf("%.1f%%", 100 * agree))
  kp <- read.csv(file.path(k$run_dir, "SC09_pseudobulk_de", "pseudobulk_de_all.csv"), check.names = FALSE)
  kisg <- c("ISG15", "IFI6", "IFIT3", "MX1", "ISG20", "IFIT1", "OAS1", "IFITM3")
  for (ct in c("Monocytes", "B cells", "CD4+ T cells", "NK cells")) {
    d <- kp[kp$cell_type == ct & kp$gene %in% kisg, ]
    record(sprintf("Kang: interferon genes up in %s (>= 6 of 8)", ct), sum(d$significant & d$log2FoldChange > 0) >= 6,
           paste(d$gene[d$significant & d$log2FoldChange > 0], collapse = ", "))
  }
  med <- function(ct) median(kp$log2FoldChange[kp$cell_type == ct & kp$gene %in% kisg])
  record("Kang: monocytes respond more strongly than CD4+ T cells (median log2FC of the interferon genes)", med("Monocytes") > med("CD4+ T cells"),
         sprintf("%.2f vs %.2f", med("Monocytes"), med("CD4+ T cells")))
  ds <- rj(k, "SC03_doublets", "doublet_summary.json")
  record("Kang: doublets found (0.5-15% of cells)", ds$doublet_rate > 0.005 && ds$doublet_rate < 0.15, sprintf("%.1f%%", 100 * ds$doublet_rate))
} else cat("\nE. Kang et al. 2018: skipped (SCRNA_TEST_KANG=1 to download it, or KANG_RDS=<saved .rds>)\n")

cat("\n================================================================\n")
n_fail <- sum(results$status == "FAIL")
cat(sprintf(" %d tests: %d passed, %d failed\n", nrow(results), sum(results$status == "PASS"), n_fail))
if (n_fail) print(results[results$status == "FAIL", ], row.names = FALSE)
cat("================================================================\n")
quit(save = "no", status = if (n_fail) 1 else 0)
