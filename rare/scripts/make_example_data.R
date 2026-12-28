#!/usr/bin/env Rscript
# =============================================================================
# rare/scripts/make_example_data.R  --  the example dataset: real patients, nothing planted
# =============================================================================
# Kremer L.S., Bader D.M., Mertes C., et al. Genetic diagnosis of Mendelian disorders via RNA sequencing.
# Nat Commun 8:15824 (2017). Fibroblast RNA-seq of patients with suspected mitochondrial disease. The FRASER package
# ships a subset: split-read and splice-site counts of 12 of these individuals, around TIMMDC1 (chr3) and MCOLN1
# (chr19), hg19. Among them are diagnosed patients with a splice defect in TIMMDC1 or MCOLN1, found in that study.
#
# The example asks: given only RNA, which genes are spliced abnormally in two of these patients? The diagnoses are
# not told to the analysis (no gene panel); expected.json records them so the result can be checked. Expression,
# one-copy expression and variants are not part of this example: these public data have no gene counts, allele
# counts or genomes for the same people.
#
#   Rscript rare/scripts/make_example_data.R --out example_rare        (needs the FRASER package: rare/install)
# Writes into --out: raw_junction_counts.tsv, raw_site_counts.tsv, genes.gtf (hg19 genes of the two regions, from
# UCSC knownGene), samples.tsv, rare.yaml (a ready run config), expected.json and README.md.
# =============================================================================
suppressPackageStartupMessages(library(optparse))
opt <- parse_args(OptionParser(option_list = list(make_option("--out", type = "character", default = "example_rare"))))
fx <- opt$out
dir.create(fx, showWarnings = FALSE, recursive = TRUE)
ext <- system.file("extdata", package = "FRASER")
if (!nzchar(ext)) stop("The FRASER package is needed (rare/install/install_rare.sh).")

# ---- split-read and splice-site counts of 12 individuals (sample1 ... sample12, as in FRASER) -------------------
ids <- NULL
for (f in c("raw_junction_counts.tsv.gz", "raw_site_counts.tsv.gz")) {
  d <- data.table::fread(file.path(ext, f))
  ids <- grep("^sample[0-9]+$", names(d), value = TRUE)
  data.table::fwrite(d, file.path(fx, sub(".gz$", "", f)), sep = "\t")
}

# ---- genes of the two regions (hg19, UCSC knownGene with NCBI gene symbols; written out so no annotation package
#      is needed): chromosome, start, end, strand, symbol ------------------------------------------------------------
genes <- c(
    "chr19	7049351	7051746	+	MBD3L2",
    "chr19	7056216	7058645	-	MBD3L3",
    "chr19	7069471	7087978	+	ZNF557",
    "chr19	7112266	7294011	-	INSR",
    "chr19	7447720	7537371	+	ARHGEF18",
    "chr19	7541756	7554286	-	PEX11G",
    "chr19	7562445	7573336	+	SAXO5",
    "chr19	7581004	7585911	+	ZNF358",
    "chr19	7587496	7598895	+	MCOLN1",
    "chr19	7599038	7626653	+	PNPLA6",
    "chr19	7660788	7683196	+	CAMSAP3",
    "chr19	7684411	7694439	-	XAB2",
    "chr19	7694671	7696510	+	PET100",
    "chr19	7696501	7698634	-	PCP2",
    "chr19	7701987	7712760	+	STXBP2",
    "chr19	7733972	7735340	+	RETN",
    "chr19	7741943	7744719	+	MCEMP1",
    "chr19	7745707	7747748	+	TRAPPC5",
    "chr19	7753643	7767032	-	FCER2",
    "chr19	7793843	7797057	-	CLEC4G",
    "chr19	7804881	7812464	-	CD209",
    "chr19	7828035	7834491	+	CLEC4M",
    "chr19	7852370	7855898	+	CLEC4GP1",
    "chr19	7895161	7929862	+	EVI5L",
    "chr19	7933605	7939326	-	PRR36",
    "chr19	7943517	7945117	-	LYPLA2P2",
    "chr19	7953390	7966908	+	LRRC8E",
    "chr19	7968765	7979363	+	MAP2K7",
    "chr19	7981032	7983980	+	TGFBR3L",
    "chr19	7985194	7988136	+	SNAPC2",
    "chr19	7989381	7991051	-	CTXN1",
    "chr19	7991603	8008708	-	TIMM44",
    "chr19	8023457	8070529	-	ELAVL1",
    "chr3	118892425	118924000	+	UPK1B",
    "chr3	118930587	118959752	-	B4GALT4",
    "chr3	119013220	119138323	+	ARHGAP31",
    "chr3	119147807	119182529	-	TMEM39A",
    "chr3	119187785	119213554	+	POGLUT1",
    "chr3	119217368	119243125	+	TIMMDC1",
    "chr3	119243140	119278481	-	CD80",
    "chr3	119298523	119308792	+	ADPRH",
    "chr3	119316695	119348658	+	PLA1A",
    "chr3	119360908	119396243	-	POPDC2",
    "chr3	119388372	119396243	-	COX17",
    "chr3	119421869	119485949	+	CFAP91",
    "chr3	119499331	119537332	+	NR1I2",
    "chr3	119540802	119813264	-	GSK3B",
    "chr3	119884328	119963325	-	GPR156"
)
g <- do.call(rbind, strsplit(genes, "\t"))
writeLines(sprintf('%s\tknownGene\texon\t%s\t%s\t.\t%s\t.\tgene_id "%s"; gene_name "%s"; transcript_id "%s.1";',
                   g[, 1], g[, 2], g[, 3], g[, 4], g[, 5], g[, 5], g[, 5]), file.path(fx, "genes.gtf"))

# ---- who is who: three individuals are the patients of this example; the other nine are the reference cohort ------
probands <- c("sample1", "sample3")   # sample2: its diagnosis (CLPP) lies outside the two regions
ss <- data.frame(sample_id = ids, role = ifelse(ids %in% probands, "proband", "control"),
                 family_id = ifelse(ids %in% probands, paste0("F", match(ids, probands)), ""))
write.table(ss, file.path(fx, "samples.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
yaml::write_yaml(list(sample_sheet = "samples.tsv", gtf_file = "genes.gtf", junction_counts_file = "raw_junction_counts.tsv",
                      site_counts_file = "raw_site_counts.tsv", min_cohort = 10, run_name = "kremer2017_splicing"),
                 file.path(fx, "rare.yaml"))
st <- read.delim(file.path(ext, "sampleTable.tsv"))
jsonlite::write_json(list(source = "Kremer et al. 2017, Nat Commun 8:15824 (subset shipped with the FRASER package)",
                          genome = "hg19", individuals = length(ids), probands = probands,
                          fraser_sample_table = st[, intersect(c("sampleID", "gene"), names(st))],
                          expected = list(sample1 = "TIMMDC1 (ranked first; with a reference cohort of only 10 not significant)",
                                          sample3 = "MCOLN1 (significant)")),
                     file.path(fx, "expected.json"), auto_unbox = TRUE, pretty = TRUE)
writeLines(c("# Example: splice defects in real patients (Kremer et al. 2017)", "",
             "Split-read and splice-site counts of 12 individuals from Kremer et al. 2017 (*Nat Commun* 8:15824), around TIMMDC1 and",
             "MCOLN1 (hg19), as shipped with the FRASER package. sample1 (TIMMDC1 defect) and sample3 (MCOLN1 defect) are the patients",
             "of this example; the other ten are the reference cohort. Nothing is planted: the diagnoses come from the study, and the",
             "analysis is not told them. Expected: MCOLN1 is a significant splicing outlier in sample3; TIMMDC1 is sample1's strongest",
             "signal but not significant with so small a cohort (50 or more individuals are recommended)."),
           file.path(fx, "README.md"))
cat(sprintf("Example ready in %s: %d individuals (%s are the patients), %d genes\n", normalizePath(fx), length(ids),
            paste(probands, collapse = ", "), length(genes)))
