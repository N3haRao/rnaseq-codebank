#!/usr/bin/env Rscript
# =============================================================================
# rare/tests/run_rare_tests.R  --  end-to-end tests of the rare-disease module
# =============================================================================
# Run from the repository root:  Rscript rare/tests/run_rare_tests.R   (needs OUTRIDER and FRASER)
#
# Test data with known answers, built from the packages' real example data:
#   * expression: the Kremer et al. 2017 fibroblast cohort shipped with OUTRIDER (119 samples), with two
#     planted outliers: gene GX ~20x lower in proband P1, gene GY ~6x higher in proband P2
#   * splicing: FRASER's example junction counts of 12 of those patients; the first three are known
#     TIMMDC1 (x2) and MCOLN1 splicing defects (Kremer 2017), renamed to the first three cohort samples
#   * mono-allelic expression: synthetic allele counts for 12 samples; P1 expresses only the alternative
#     allele at the SNVs of GX; gene GZ is mono-allelic in half of the samples (like an imprinted gene)
#   * variants: P1's VCF has a rare variant in GX (kept) and a common one (population AF 0.3, left out)
# Checks:
#   A. a full run finishes and writes every expected file
#   B. P1: GX is the top candidate, with an expression outlier (low) AND mono-allelic expression, and one rare variant
#   C. P2: GY is an expression outlier (high); P3: MCOLN1 is a splicing outlier; TIMMDC1 ranks first by p in P1
#   D. GZ is marked as mono-allelic in many cohort samples; the common variant is not listed
#   E. a rerun from saved parameters gives the same candidates
#   F. bad inputs: no proband -> R01 fails; too small a cohort -> outlier steps are skipped with a warning
# Exit code 0 = all passed. Test runs go to rare/tests/output/ (ignored by git).
# =============================================================================

REPO_ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "rare/tests/x"), "..", ".."))
})
setwd(REPO_ROOT)
source(file.path(REPO_ROOT, "R", "utils.R"))
out_root <- file.path(REPO_ROOT, "rare", "tests", "output")
unlink(out_root, recursive = TRUE); dir.create(out_root, recursive = TRUE)
fx <- file.path(out_root, "fixtures"); dir.create(fx)
rscript <- file.path(R.home("bin"), "Rscript")
results <- data.frame(test = character(0), status = character(0), detail = character(0))
record <- function(test, ok, detail = "") {
  results[nrow(results) + 1, ] <<- list(test, if (isTRUE(ok)) "PASS" else "FAIL", detail)
  cat(sprintf("  [%s] %s %s\n", if (isTRUE(ok)) "PASS" else "FAIL", test, if (nzchar(detail)) paste0("- ", detail) else ""))
}
run_rare <- function(args) {
  before <- list.dirs(out_root, recursive = FALSE)
  log <- tempfile(fileext = ".log")
  code <- system2(rscript, c("rare/scripts/run_rare.R", "--runs_dir", shQuote(out_root), args), stdout = log, stderr = log)
  after <- setdiff(list.dirs(out_root, recursive = FALSE), before)
  list(code = code, run_dir = if (length(after)) after[1] else NA, log = log)
}

# ---- Test data ------------------------------------------------------------------------------
set.seed(11)
k <- read.delim(system.file("extdata", "KremerNBaderSmall.tsv", package = "OUTRIDER"), check.names = FALSE)
k <- as.matrix(k)
ids <- colnames(k); P1 <- ids[1]; P2 <- ids[2]; P3 <- ids[3]
mu <- rowMeans(k); ord <- order(-mu)
GX <- rownames(k)[ord[60]]; GY <- rownames(k)[ord[90]]; GZ <- rownames(k)[ord[120]]
k[GX, P1] <- round(k[GX, P1] * 0.05)
k[GY, P2] <- round(k[GY, P2] * 6)
data.table::fwrite(data.frame(gene_id = rownames(k), k, check.names = FALSE), file.path(fx, "counts.csv"))
# GTF: the three planted genes (made-up positions on chr1) and the three known splicing genes (hg19)
gtf <- c(sprintf('chr1\tt\texon\t1000000\t1050000\t.\t+\t.\tgene_id "GX1"; gene_name "%s"; transcript_id "TX1";', GX),
         sprintf('chr1\tt\texon\t2000000\t2020000\t.\t+\t.\tgene_id "GY1"; gene_name "%s"; transcript_id "TY1";', GY),
         sprintf('chr1\tt\texon\t3000000\t3010000\t.\t+\t.\tgene_id "GZ1"; gene_name "%s"; transcript_id "TZ1";', GZ),
         'chr3\tt\texon\t119217368\t119243937\t.\t+\t.\tgene_id "G1"; gene_name "TIMMDC1"; transcript_id "T1";',
         'chr19\tt\texon\t7587496\t7598895\t.\t+\t.\tgene_id "G2"; gene_name "MCOLN1"; transcript_id "T2";',
         'chr19\tt\texon\t6361463\t6368919\t.\t+\t.\tgene_id "G3"; gene_name "CLPP"; transcript_id "T3";')
writeLines(gtf, file.path(fx, "genes.gtf"))
# splicing: FRASER's 12 example samples renamed to the first 12 cohort samples
ext <- system.file("extdata", package = "FRASER")
for (f in c("raw_junction_counts.tsv.gz", "raw_site_counts.tsv.gz")) {
  d <- data.table::fread(file.path(ext, f))
  data.table::setnames(d, paste0("sample", 1:12), ids[1:12])
  data.table::fwrite(d, file.path(fx, sub(".gz$", "", f)), sep = "\t")
}
# allele counts (12 samples) and P1's VCF
snv_pos <- sort(c(sample(4e6:9e6, 300), 1010000, 1020500, 1031000, 3002000, 3004000))
write_alleles <- function(s) {
  n <- rpois(length(snv_pos), 60) + 12
  pfrac <- rbeta(length(snv_pos), 40, 40)
  if (s == P1) pfrac[snv_pos %in% c(1010000, 1020500, 1031000)] <- 0.97
  if (match(s, ids) %% 2 == 0) pfrac[snv_pos %in% c(3002000, 3004000)] <- 0.02
  alt <- rbinom(length(n), n, pfrac)
  d <- data.frame(contig = "chr1", position = snv_pos, variantID = ".", refAllele = "A", altAllele = "G",
                  refCount = n - alt, altCount = alt, totalCount = n)
  p <- file.path(fx, paste0(s, "_alleles.tsv")); write.table(d, p, sep = "\t", quote = FALSE, row.names = FALSE); p
}
allele_files <- vapply(ids[1:12], write_alleles, "")
vcf <- c("##fileformat=VCFv4.2", '##INFO=<ID=gnomAD_AF,Number=A,Type=Float,Description="AF">',
         paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", P1), collapse = "\t"),
         sprintf("chr1\t%d\t.\tA\tG\t50\tPASS\tgnomAD_AF=0.35\tGT\t0/1", snv_pos),   # common SNPs (used for allele counts)
         "chr1\t1025000\t.\tC\tT\t50\tPASS\tgnomAD_AF=0.00002\tGT\t0/1",
         "chr1\t1040000\t.\tG\tA\t50\tPASS\tgnomAD_AF=0.3\tGT\t0/1")
vcf <- vcf[order(grepl("^chr1", vcf), as.integer(sub("^chr1\t([0-9]+).*$", "\\1", ifelse(grepl("^chr1", vcf), vcf, "chr1\t0"))))]
writeLines(vcf, file.path(fx, "P1.vcf"))
ss <- data.frame(sample_id = ids, role = c("proband", "proband", "proband", rep("control", length(ids) - 3)),
                 family_id = c("F1", "F2", "F3", rep(NA, length(ids) - 3)), allele_counts = NA, vcf = NA)
ss$allele_counts[1:12] <- basename(allele_files)
ss$vcf[1] <- "P1.vcf"
write.table(ss, file.path(fx, "samples.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
cfg <- list(sample_sheet = "samples.tsv", counts_file = "counts.csv", gtf_file = "genes.gtf",
            junction_counts_file = "raw_junction_counts.tsv", site_counts_file = "raw_site_counts.tsv",
            min_cohort = 10, candidate_genes = list("TIMMDC1"), run_name = "planted")
yaml::write_yaml(cfg, file.path(fx, "rare.yaml"))
cat(sprintf("Planted: %s low in %s, %s high in %s, MAE in %s for %s; GZ = %s\n", GX, P1, GY, P2, GX, P1, GZ))

# ---- A. full run ------------------------------------------------------------------------------
cat("A. full run\n")
r <- run_rare(c("--config", shQuote(file.path(fx, "rare.yaml"))))
rd <- r$run_dir
record("A1 run succeeds", r$code == 0 && !is.na(rd), if (r$code != 0) paste(tail(readLines(r$log), 8), collapse = " | ") else "")
want <- c("R01_validate_inputs/validation_report.json", "R02_qc_identity/qc_samples.csv", "R03_expression_outliers/outliers.csv",
          "R04_splicing_outliers/outliers.csv", "R05_monoallelic/mae_results.csv", "R06_candidates/candidates_all.csv",
          "R07_report/report.md", "R07_report/methods.md", "provenance.json", "run_summary.json",
          file.path("R03_expression_outliers/figures", paste0(P1, "_volcano.png")), file.path("R05_monoallelic/figures", paste0(P1, "_mae.png")))
miss <- want[!file.exists(file.path(rd, want))]
record("A2 expected files", !length(miss), paste(miss, collapse = ", "))

# ---- B-D. the planted answers --------------------------------------------------------------------
cat("B-D. planted answers\n")
c1 <- read_table_file(file.path(rd, "R06_candidates", P1, "candidates.csv"))
record("B1 GX is P1's top candidate", c1$gene[1] == GX, paste("top:", c1$gene[1]))
record("B2 GX has expression (low) and MAE", grepl("^low", c1$expression[1]) && grepl("^alt", c1$mae[1]) && c1$n_rna_signals[1] >= 2,
       paste(c1$expression[1], "|", c1$mae[1]))
record("B3 one rare variant in GX (common one left out)", identical(as.integer(c1$rare_variants[1]), 1L) && !grepl("1040000", c1$variant_list[1]),
       c1$variant_list[1])
ex <- read_table_file(file.path(rd, "R03_expression_outliers", "outliers.csv"))
record("C1 GY high in P2", any(ex$sampleID == P2 & ex$gene_name == GY & ex$direction == "high"))
sp <- read_table_file(file.path(rd, "R04_splicing_outliers", "outliers.csv"))
record("C2 MCOLN1 splicing outlier in P3", any(sp$sampleID == P3 & grepl("MCOLN1", sp$gene_name)))
c2 <- read_table_file(file.path(rd, "R06_candidates", P2, "candidates.csv"))
record("C5 P2's top candidate is GY (common mono-allelic GZ ranked below)", c2$gene[1] == GY && which(c2$gene == GZ) > 1, paste("order:", paste(head(c2$gene, 3), collapse = ", ")))
s1 <- read_table_file(file.path(rd, "R04_splicing_outliers", P1, "splicing.csv"))
record("C3 TIMMDC1 first by p in P1", identical(s1$gene_name[1], "TIMMDC1"), paste("first:", s1$gene_name[1]))
record("C4 TIMMDC1 (panel) listed for P1", any(c1$gene == "TIMMDC1" & c1$candidate_panel))
m1 <- read_table_file(file.path(rd, "R05_monoallelic", P1, "mae.csv"))
gz <- m1[m1$gene_name == GZ, ]
record("D1 GZ marked as common in the cohort", nrow(gz) > 0 && max(gz$cohort_mae_fraction, na.rm = TRUE) >= 0.3,
       sprintf("cohort fraction %s", paste(unique(gz$cohort_mae_fraction), collapse = ",")))
fp <- read_table_file(file.path(rd, "R03_expression_outliers", "outliers.csv"))
record("D2 few outliers in controls", mean(table(factor(fp$sampleID, levels = ids))[ids[4:length(ids)]] == 0) > 0.8)

# ---- E. rerun ---------------------------------------------------------------------------------------
cat("E. rerun from saved parameters\n")
r2 <- run_rare(c("--based_on", shQuote(rd), "--steps", "1-7"))
c1b <- if (!is.na(r2$run_dir)) read_table_file(file.path(r2$run_dir, "R06_candidates", P1, "candidates.csv")) else NULL
record("E1 same candidates", !is.null(c1b) && identical(c1b$gene[1:5], c1$gene[1:5]))

# ---- F. bad inputs ----------------------------------------------------------------------------------
cat("F. bad inputs\n")
bad <- ss; bad$role <- "control"; write.table(bad, file.path(fx, "noproband.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
r3 <- run_rare(c("--sample_sheet", shQuote(file.path(fx, "noproband.tsv")), "--counts_file", shQuote(file.path(fx, "counts.csv"))))
v3 <- read_json_file(file.path(r3$run_dir, "R01_validate_inputs", "validation_report.json"))
record("F1 no proband -> R01 fails", r3$code != 0 && "probands" %in% v3$checks$id)
small <- ss[1:15, ]; write.table(small, file.path(fx, "small.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
r4 <- run_rare(c("--sample_sheet", shQuote(file.path(fx, "small.tsv")), "--counts_file", shQuote(file.path(fx, "counts.csv")), "--steps", "1-3,5-7"))
v4 <- read_json_file(file.path(r4$run_dir, "R01_validate_inputs", "validation_report.json"))
e4 <- read_json_file(file.path(r4$run_dir, "R03_expression_outliers", "expression_summary.json"))
record("F2 small cohort: warning, R03 skipped, run still finishes", r4$code == 0 && any(v4$checks$id == "cohort_expression" & v4$checks$status == "warning") && isFALSE(e4$ran))

cat(sprintf("\n%d passed, %d failed\n", sum(results$status == "PASS"), sum(results$status == "FAIL")))
write.csv(results, file.path(out_root, "test_results.csv"), row.names = FALSE)
quit(save = "no", status = if (any(results$status == "FAIL")) 1 else 0)
