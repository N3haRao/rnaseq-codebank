#!/usr/bin/env Rscript
# =============================================================================
# rare/tests/make_test_data.R  --  test data with planted answers for the rare-disease module's tests
# =============================================================================
# The website's example is real data only (rare/scripts/make_example_data.R). These test data plant answers into the
# packages' real example data so every part of the module is tested, one-copy expression and VCFs included
# (needs OUTRIDER and FRASER). The expression and splicing samples are different people here, renamed to match:
# fine for testing the code, not for showing results.
#   * expression: the Kremer et al. 2017 fibroblast cohort shipped with OUTRIDER (119 samples), with two planted
#     outliers: gene GX ~20x lower in proband P1, gene GY ~6x higher in proband P2
#   * splicing: FRASER's example junction counts of 12 of those patients; the first three are known TIMMDC1 (x2)
#     and MCOLN1 splicing defects (Kremer 2017), renamed to the first three cohort samples
#   * mono-allelic expression: synthetic allele counts for 12 samples; P1 expresses only the alternative allele at
#     the SNVs of GX; gene GZ is mono-allelic in half of the samples (like an imprinted gene)
#   * variants: P1's VCF has a rare variant in GX and a common one (population AF 0.3)
# Writes into --out: counts.csv, genes.gtf, raw_junction_counts.tsv, raw_site_counts.tsv, <sample>_alleles.tsv,
# P1.vcf, samples.tsv, rare.yaml (a ready run config) and truth.json (the planted answers).
#   Rscript rare/tests/make_test_data.R --out test_rare
# =============================================================================
suppressPackageStartupMessages(library(optparse))
opt <- parse_args(OptionParser(option_list = list(make_option("--out", type = "character", default = "example_rare"))))
fx <- opt$out
dir.create(fx, showWarnings = FALSE, recursive = TRUE)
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
truth <- list(P1 = P1, P2 = P2, P3 = P3, GX = GX, GY = GY, GZ = GZ)
jsonlite::write_json(truth, file.path(fx, "truth.json"), auto_unbox = TRUE, pretty = TRUE)
cat(sprintf("Planted: %s low in %s, %s high in %s, MAE in %s for %s; GZ = %s\n", GX, P1, GY, P2, GX, P1, GZ))

